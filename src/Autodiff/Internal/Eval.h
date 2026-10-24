/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Eval.h
 *  模块:   autodiff（L9 自动微分） / internal（求值内核共享声明）
 *  职责:   三种微分形态共用的求值内核的内部入口声明
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 三种形态共用一个内核**：前向、反向（tape）、tape-free 反向与高阶
 *      路径**共用同一张图、同一张规则表、同一套求值顺序** ⇒ 形态差异只落在
 *      "原值是存下来还是重算出来"（13 篇 §4.1）。若每种形态各写一份求值循环，
 *      "前向与反向必须逐点一致"这条断言就退化成"几份副本碰巧相等"。
 *
 *      **R2 求值顺序唯一**：按节点编号序求值（编号序即拓扑序，盒式头 R3）⇒
 *      原值与朴素求值**逐位相同**；反向扫描按编号逆序 ⇒ 伴随累加次序固定
 *      ⇒ 同输入下梯度**逐位可复现**（13 篇 §4.2）。
 *
 *      **R3 求值缓冲走 Core 的分配原语**：求值需要长度 = 节点数 / 输入数的缓冲
 *      ⇒ 长度**由调用方决定**、无可证上界 ⇒ 不可走"有界分配"路线 ⇒ 只能经
 *      `XmMem_Alloc` 申请并**显式判 NULL**（28 篇 D-45 ③；25 篇 §3：分配失败
 *      必须被处理，不是进程终止）。本层**零标准库动态容器**（见 GraphInternal.h
 *      盒式头 R2）。
 *------------------------------------------------------------------------------
 *  依赖:   autodiff/internal/graphinternal、autodiff/graph
 *  导出:   xm::ad（内部 C++ 面；不承诺 ABI）
 *  不变量: ① 求值不修改图、不修改注册表 ⇒ 可重入；
 *          ② 失败时不写任何出参
 *  线程:   confined（与被求值的图同约束）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9 落地：求值内核共享声明）
 *      2026-10-23  rev2  求值缓冲由标准库动态容器改为经 Core 分配原语申请、
 *                       显式判 NULL 的 `AdBuf`（分配失败 ⇒ XM_OOM）
 *      2026-10-23  rev3  补泰勒模式的内部入口 `AdEvalTaylorSeries`
 *                       （L9-T7：k ≥ 4 走泰勒模式）
 *      2026-10-24  rev4  `AdWriteUnverified` 的 `err` 出参**必写**（26 篇 V1-001
 *                       契约订正）：删除"err 为 NULL 则跳过写"的容错分支（03 篇
 *                       §8 范式 1 第 2 条）⇒ 内部面零 ABI 漂移。
 *============================================================================*/
#ifndef XMATH_AUTODIFF_INTERNAL_EVAL_H
#define XMATH_AUTODIFF_INTERNAL_EVAL_H

#include "Autodiff/Internal/GraphInternal.h"

#include <cstdint>

namespace xm {
namespace ad {

/**
 * @brief 求值统计（写进 `XmAdResultInfo`）。[INTERNAL]
 */
struct AdEvalStats {
    int64_t  nodeCount{0};   ///< 本次求值实际参与的节点数
    int64_t  branchTaken{0}; ///< 触发了分支判定的节点数
    uint32_t flags{0};       ///< 标志位（XM_AD_FLAG_*）
};

/**
 * @brief 原值的取得方式（tape 与 tape-free 的唯一差别）。[INTERNAL]
 */
enum class AdValueMode {
    Store,    ///< 驻留：原值存进缓冲（tape 形态）
    Recompute ///< 重算：原值按需重算，不驻留（tape-free 形态）
};

/**
 * @brief 原值求值（按节点编号序；不含切向量与伴随量）。[INTERNAL]
 * @param[in]  g      图；不可为 NULL。
 * @param[in]  inputs 输入节点的值（长度 = 输入节点数）。
 * @param[out] values 各节点的原值（长度 = 节点数）；失败时不保证已写。
 * @param[out] stats  统计量；可为 NULL。
 * @note `values` 的长度 = 节点数 ⇒ 由调用方决定、无可证上界 ⇒ 内部经 Core
 *       的分配原语申请并显式判 NULL；分配失败 ⇒ `XM_OOM`。
 */
XmStatus AdEvalPrimal(const XmAdGraph* g, const double* inputs, AdBuf<double>& values,
                      AdEvalStats* stats);

/**
 * @brief 前向（切向量）求值：一次扫描同时得原值与切向量。[INTERNAL]
 * @param[in]  g         图；不可为 NULL。
 * @param[in]  inputs    输入节点的值。
 * @param[in]  direction 方向向量（长度 = 输入节点数）。
 * @param[out] values    各节点的原值；失败时不保证已写。
 * @param[out] tangents  各节点的切向量；失败时不保证已写。
 * @param[out] stats     统计量；可为 NULL。
 */
XmStatus AdEvalDirectional(const XmAdGraph* g, const double* inputs, const double* direction,
                           AdBuf<double>& values, AdBuf<double>& tangents, AdEvalStats* stats);

/**
 * @brief 反向（伴随）求值：原值阶段 + 伴随回传。[INTERNAL]
 * @param[in]  g          图；不可为 NULL。
 * @param[in]  inputs     输入节点的值。
 * @param[in]  outputNode 被求导的标量输出节点。
 * @param[in]  mode       原值取得方式（驻留 / 重算）。
 * @param[out] values     原值缓冲（Store 模式下被填满；Recompute 模式下仅作临时）。
 * @param[out] adjoints   各节点的伴随量；失败时不保证已写。
 * @param[out] stats      统计量；可为 NULL。
 */
XmStatus AdEvalGradient(const XmAdGraph* g, const double* inputs, int32_t outputNode, AdValueMode mode,
                         AdBuf<double>& values, AdBuf<double>& adjoints, AdEvalStats* stats);

/**
 * @brief 高阶路径：对偶数前向 + 对偶数伴随反向 ⇒ Hessian-向量积。[INTERNAL]
 * @param[in]  g          图；不可为 NULL。
 * @param[in]  inputs     输入节点的值。
 * @param[in]  outputNode 被求导的标量输出节点。
 * @param[in]  direction  方向向量（长度 = 输入节点数）。
 * @param[out] hvp        Hessian-向量积的分量（长度 = 输入节点数）。
 * @param[out] stats      统计量；可为 NULL。
 * @note 本路径**不经可扩展的注册表**：高阶需要对算子做类型泛型实例化，而注册表
 *       里的规则是已定型的双精度函数指针（13 篇 / HighOrder.h 盒式头 R3）。
 */
XmStatus AdEvalHessianVector(const XmAdGraph* g, const double* inputs, int32_t outputNode,
                             const double* direction, AdBuf<double>& hvp, AdEvalStats* stats);

/**
 * @brief 泰勒模式：单次扫描携带截断泰勒级数 ⇒ 1..k 阶方向导数。[INTERNAL]
 * @param[in]  g          图；不可为 NULL。
 * @param[in]  inputs     输入节点的值。
 * @param[in]  outputNode 被求导的标量输出节点。
 * @param[in]  direction  方向向量（长度 = 输入节点数）。
 * @param[in]  order      截断阶数（2 ≤ order ≤ `kTaylorMaxOrder`）。
 * @param[out] derivs     方向导数（长度 = order）：derivs[m−1] = m 阶方向导数。
 * @param[out] stats      统计量；可为 NULL。
 * @note 本路径同样**不经可扩展的注册表**（与 `AdEvalHessianVector` 同一理由）。
 * @note 方向导数 = m!·c[m]（c[m] 是 f(x + t·v) 的 t^m 系数）。
 */
XmStatus AdEvalTaylorSeries(const XmAdGraph* g, const double* inputs, int32_t outputNode,
                            const double* direction, int32_t order, AdBuf<double>& derivs,
                            AdEvalStats* stats);

/**
 * @brief 校验求值请求（结构大小 / 输入元数 / 图是否已终结化）。[INTERNAL]
 * @param[in] g   图；不可为 NULL。
 * @param[in] req 求值请求；不可为 NULL。
 * @return XmStatus 校验通过返回 XM_OK。
 */
XmStatus AdCheckEvalRequest(const XmAdGraph* g, const XmAdEvalRequest* req);

/**
 * @brief 校验输出缓冲（两段式；容量不足 ⇒ `XM_OVERFLOW` 并写需求数）。[INTERNAL]
 * @param[in,out] res 输出描述；不可为 NULL。
 * @param[in]     need 需要的元素数。
 */
XmStatus AdCheckEvalResult(XmAdEvalResult* res, int32_t need);

/**
 * @brief 写"误差界不可认证"的出参。[INTERNAL]
 * @param[out] err  误差界；**不可为 NULL**（调用方已校验；必填契约见 03 篇 §3.3 /
 *                  §8 范式 1 第 2 条）⇒ 本函数**必写** `err`。
 * @param[out] info 结果信息；可为 NULL（调用方未要则不写）。
 * @note 当前构型**未接入横切-V 的球 / 区间算术** ⇒ 导数与原值的误差界
 *       **不可认证** ⇒ `err` 恒为 `{+inf, +inf}`、`cert` 恒为 `XM_CERT_UNVERIFIED`。
 *       **不得**用 0 冒充精确（03 篇 §3.1）。接缝：横切-V 落地后由球半径沿链式
 *       法则传播替换本处（13 篇 §4.9）。
 * @note **不得**再写"若 err 为 NULL 则跳过"的容错分支：03 篇 §8 范式 1 第 2 条
 *       明令「误差界出参必填，不允许『可空即表示不要』」⇒ 静默吞掉"不可认证"
 *       这一事实会让调用方无从区分"这是不可认证的 +inf 界"与"我压根没要界"。
 */
void AdWriteUnverified(XmErrBound* err, XmAdResultInfo* info);

} /* namespace ad */
} /* namespace xm */

#endif /* XMATH_AUTODIFF_INTERNAL_EVAL_H */
