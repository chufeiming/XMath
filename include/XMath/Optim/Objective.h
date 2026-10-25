/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Objective.h
 *  模块:   optim（L5 优化） / objective（目标与梯度契约）
 *  职责:   目标 / 梯度 / 雅可比的回调契约、梯度来源分派与梯度一致性自检
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 回调是本层唯一的求值入口，XMath 不缓存、不复制问题对象**：求解器只经
 *      回调访问目标与约束 ⇒ 同一份问题表达可被内点法（要雅可比）、一阶方法（不要
 *      雅可比）、LP 求解器（要 A 矩阵）读懂（09 篇 §2）。回调返回的非 `XM_OK`
 *      状态码被**原样传播**，**不得**转成"未收敛"（01 篇 §6 禁吞错）。
 *
 *      **R2 复数求值回调必须独立存在**：`XM_GRAD_NUMERIC` 的默认后端是**复步长**
 *      （09 篇 §4.2），而公共 ABI 的 f64 复数按 03 篇 §2.3 由**实部虚部两个出参**
 *      承载 ⇒ 复数求值不能靠"传 NaN 虚部"之类的技巧糊弄，必须有独立的 `evaluateC`。
 *
 *      **R3 自动微分梯度模式恒不可用**：`XM_GRAD_AUTO` 需要 L9（自动微分），而 L9 的
 *      层号在 L5 **之后**（00 篇 §3.1「层号即依赖序，只向下」）⇒ 本层**不得**依赖
 *      L9 ⇒ `XM_GRAD_AUTO` **恒返回 `XM_UNSUPPORTED`**（28 篇 D-15），**不得**静默
 *      回退到数值微分。梯度由调用方提供。
 *
 *      **R4 复步长微分层内自实现，不复用 L6**：L6（数值方法）在 L5 **之后** ⇒ 复用
 *      L6 的复步长后端就是**向上依赖**（09 篇 §3 的依赖纪律，24 篇 §2 的 `Optim/`
 *      行已把 `Numeric/` 从依赖面删掉）⇒ 复步长微分在 `src/Optim/Gradient.cpp` 内
 *      **层内自实现**；若上游将来裁定 L5→L6 合法，该实现可整体平移到 L6 的共享设施
 *      （**内部实现替换，不动 ABI**）——与 09 篇 §3 对抛物线插值的处置同款。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status
 *  导出:   XmOptimEval、XmOptimEvalC、XmOptimGrad、XmOptimJac、XmGradSource、
 *          XmOptimObjective、XmOptimGradientCheck、XmOptim_GradSourceSupported、
 *          XmOptim_Gradient、XmOptim_CheckGradient
 *  不变量: ① 回调返回的非 XM_OK 状态码被原样传播，不改写；② XM_GRAD_AUTO 恒返回
 *          XM_UNSUPPORTED（绝不静默回退到数值微分）；③ 复步长的虚部步长取固定值
 *          1e-30（截断 O(h²) ≈ 1e-60 远低于 eps ≈ 2.2e-16，且 h² 不下溢）；④ 失败路径
 *          不写 g / err / check（22 篇 §3.1；梯度在层内工作区算完才一次性提交）
 *  线程:   immutable（纯函数；回调自身的线程安全由调用方负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev3  W-N6e（负责人裁定「回调码算失败路径」）：补 `@note`
 *                        明写——解析梯度 / 目标 / 复数求值回调返回**非 `XM_OK`**
 *                        时本入口**原样传播**该状态码 ⇒ 返回码非 `XM_OK` ⇒ 这
 *                        **就是**失败路径 ⇒ 按 22 篇 §3.1 **不写** `g` / `err` /
 *                        `check`。**纯注释变更 ⇒ 公共 API 签名与 ABI 零漂移**。
 *      2026-10-25  rev2  **补登记 `XM_OOM` 与工作区语义**（22 篇 §3.1 通则的
 *                        配套公共面动作；26 篇 A-171 的 **P2 + P3** 整改）：
 *                        ① `XmOptim_Gradient` 补 `@retval XM_OOM`（层内临时工作区
 *                        申请失败）；② `XmOptim_CheckGradient` 补 `@retval XM_OOM`
 *                        （**此前漏列**，实现早已可返回该码）；③ 补 `@note` 说明
 *                        "内部工作区算完 → 最后一次性提交"、失败路径不写 `g` / `err`，
 *                        以及**解析梯度回调收到的是层内工作区**（不是调用方的 `g`）。
 *                        ★ **纯注释变更 ⇒ 公共 API 签名与 ABI 零漂移**。
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第一批 —— 目标与梯度契约）
 *============================================================================*/
#ifndef XMATH_OPTIM_OBJECTIVE_H
#define XMATH_OPTIM_OBJECTIVE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 目标函数求值回调。[STABLE]
 * @param[in]  x        决策变量点；长度 n。
 * @param[in]  n        决策变量维数；> 0。
 * @param[out] f        目标值 f(x)；**必填**，失败时不写。
 * @param[in]  userData 调用方上下文；原样回传。
 * @return XmStatus 成功返回 XM_OK。
 * @note 回调返回的非 XM_OK 状态码被本层**原样传播**（01 篇 §6 禁吞错）：例如
 *       `XM_DOMAIN` 表示"定义域外"（如 log 的负参数），本层立即中止求解。
 * @see XmOptimObjective
 */
typedef XmStatus (*XmOptimEval)(const double* x, int64_t n, double* f, void* userData);

/**
 * @brief **复数**目标求值回调（复步长微分的唯一入口）。[STABLE]
 * @param[in]  xr       决策变量实部；长度 n。
 * @param[in]  xi       决策变量虚部；长度 n（实数微分路径恒传全 0）。
 * @param[in]  n        决策变量维数；> 0。
 * @param[out] fr       复数目标值的实部；**必填**，失败时不写。
 * @param[out] fi       复数目标值的虚部；**必填**，失败时不写。
 * @param[in]  userData 调用方上下文；原样回传。
 * @return XmStatus 成功返回 XM_OK。
 * @note **必须独立于实数回调存在**（盒式头 R2）：公共 ABI 的 f64 复数由实部虚部两个
 *       出参承载（03 篇 §2.3）⇒ 不能靠"传 NaN 虚部"之类的技巧复用实数回调。
 * @note 回调内部**必须保留虚部的符号与量级**（不得把虚部直接丢掉或取绝对值），
 *       否则复步长的"无相消"优势荡然无存（09 篇 §4.2）。
 * @see XmOptim_Gradient
 */
typedef XmStatus (*XmOptimEvalC)(const double* xr, const double* xi, int64_t n, double* fr, double* fi,
                                  void* userData);

/**
 * @brief 解析梯度求值回调。[STABLE]
 * @param[in]  x        决策变量点；长度 n。
 * @param[in]  n        决策变量维数；> 0。
 * @param[out] g        梯度分量；**必填**，长度 n；失败时不写。
 * @param[in]  userData 调用方上下文；原样回传。
 * @return XmStatus 成功返回 XM_OK。
 * @note 解析梯度**最准确也最快**，但最常见的优化 bug 是"梯度与函数不一致"
 *       （09 篇 §4.2）⇒ 求解前建议跑一次 `XmOptim_CheckGradient`。
 * @see XmOptim_CheckGradient
 */
typedef XmStatus (*XmOptimGrad)(const double* x, int64_t n, double* g, void* userData);

/**
 * @brief 约束雅可比求值回调。[STABLE]
 * @param[in]  x        决策变量点；长度 n。
 * @param[in]  n        决策变量维数；> 0。
 * @param[in]  m        约束条数；> 0。
 * @param[out] J        雅可比矩阵；**行主序**、尺寸 m × n；**必填**，失败时不写。
 * @param[in]  userData 调用方上下文；原样回传。
 * @return XmStatus 成功返回 XM_OK。
 * @note 行主序（`J[k * n + j]` 是第 k 条约束对第 j 个变量的偏导）是本层的**冻结
 *       布局**（09 篇 §2.1）⇒ 调用方与后端必须一致。
 * @see XmOptimConstraint
 */
typedef XmStatus (*XmOptimJac)(const double* x, int64_t n, int64_t m, double* J, void* userData);

/**
 * @brief 梯度来源（枚举即 ABI；值一经发布不改）。[STABLE]
 * @note `XM_GRAD_AUTO` **当前恒不可用**（28 篇 D-15：L9 在 L5 之后，L5 不得依赖
 *       L9）⇒ 请求它恒返回 `XM_UNSUPPORTED`，**不得**静默回退到数值微分。
 */
typedef enum XmGradSource {
    XM_GRAD_ANALYTIC = 0, ///< 调用方提供解析梯度（默认）
    XM_GRAD_NUMERIC  = 1, ///< 由本层数值微分（复步长优先；需 `evaluateC`）
    XM_GRAD_AUTO     = 2  ///< 由自动微分后端提供（**当前恒不可用**，见盒式头 R3）
} XmGradSource;

/**
 * @brief 目标函数描述（只读引用；调用方持有其生命周期）。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmOptimObjective)`**；小于当前尺寸 ⇒
 *       `XM_BAD_PARAM`（否则实现会读到调用方未提供的字段）。
 * @note `reserved` **必须置 0**（非 0 属调用方违约，本层判 `XM_BAD_PARAM`）。
 */
typedef struct XmOptimObjective {
    uint32_t     structSize; ///< 调用方必须填 sizeof(XmOptimObjective)
    int64_t      n;          ///< 决策变量维数；> 0
    XmOptimEval  evaluate;   ///< 目标求值回调；**必填**
    XmOptimEvalC evaluateC;  ///< 复数目标求值回调；XM_GRAD_NUMERIC 时**必填**
    XmOptimGrad  gradient;   ///< 解析梯度回调；XM_GRAD_ANALYTIC 时**必填**
    void*        userData;   ///< 调用方上下文；原样回传给三个回调；可为 NULL
    uint8_t      gradSource; ///< XmGradSource；0 = 解析
    uint8_t      reserved[7];///< 保留；必须置 0
} XmOptimObjective;

/**
 * @brief 梯度一致性自检的**残差型诊断量**（**不是**误差上界）。[STABLE]
 * @note **与 `XmErrBound` 是两个类型**（03 篇 §3.4）：本结构里的量是"在给定点直接
 *       算得"的诊断量，**不蕴含**梯度的误差；本层**不**用它冒充误差上界。
 * @note 失败路径**不写**本结构（22 篇 §3.1；03 篇 §3.4 第 4 条）。
 */
typedef struct XmOptimGradientCheck {
    uint32_t structSize;  ///< 调用方必须填 sizeof(XmOptimGradientCheck)
    double   relDiff;     ///< 解析梯度与复步长参考梯度的相对差
    double   gradInfNorm; ///< 解析梯度的无穷范数
    double   refInfNorm;  ///< 参考梯度（复步长）的无穷范数
    int64_t  evaluations; ///< 本次自检消耗的目标求值次数
    uint8_t  reserved[4]; ///< 保留；必须置 0
} XmOptimGradientCheck;

/**
 * @brief 查询某个梯度来源在当前问题下**是否可用**。[STABLE]
 * @param[in] src 梯度来源；必须是 `XmGradSource` 的合法值。
 * @param[in] obj 目标描述；可为 NULL（此时只判枚举本身是否被本层支持）。
 * @return XmStatus 可用返回 XM_OK。
 * @retval XM_BAD_PARAM     src 不是合法枚举值；或 src 需要回调而 obj 为空 / 回调缺失。
 * @retval XM_UNSUPPORTED   src == XM_GRAD_AUTO（**恒如此**，28 篇 D-15）；
 *                           或 src == XM_GRAD_NUMERIC 而 `obj->evaluateC` 为空
 *                           （复数回调缺失 ⇒ 无法做复步长微分）。
 * @note 本函数**不写任何出参**（它只回答"能不能"），故无 `XmErrBound` 出参。
 * @see XmOptim_Gradient
 */
XmStatus XmOptim_GradSourceSupported(XmGradSource src, const XmOptimObjective* obj);

/**
 * @brief 按 `gradSource` 求梯度（解析 / 数值微分分派）。[STABLE]
 * @param[in]  obj 目标描述；**必填**；`obj->structSize` 必须匹配。
 * @param[in]  x   决策变量点；长度 n；**必填**。
 * @param[in]  n   决策变量维数；必须等于 `obj->n`。
 * @param[out] g   梯度分量；长度 n；**必填**；失败时不写（保持调用方原值）。
 * @param[out] err 误差界出参；**必填**；成功时恒填 `+inf / +inf`（见下）；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM   参数为空、`n` 与 `obj->n` 不符、`obj->structSize` 不匹配、
 *                         `reserved` 非 0，或所需的回调缺失。
 * @retval XM_UNSUPPORTED `gradSource == XM_GRAD_AUTO`（**恒如此**）；或
 *                         `gradSource == XM_GRAD_NUMERIC` 而 `evaluateC` 为空。
 * @retval XM_DOMAIN      目标回调报告定义域外（状态码**原样传播**）。
 * @retval XM_NUMERIC     求值过程中产生 NaN / Inf（03 篇 §5）。
 * @retval XM_OOM         层内临时工作区（梯度缓冲）申请失败。
 * @note **`err` 恒为 `+inf / +inf`**（03 篇 §3.3 的"双重未知"出口）：解析梯度的
 *       正确性由**调用方**负责（本层无从给出上界）；复步长微分的截断项需要
 *       `‖f'''‖` 的上界，本层同样无从获得 ⇒ **不得**把残差或估计值填进 `err`。
 * @note 数值微分路径**优先复步长**（截断 O(h²)、无相消，09 篇 §4.2）；虚部步长固定
 *       取 `h = 1e-30`（截断 ≈ 1e-60 远低于 eps ≈ 2.2e-16，且 `h²` 不下溢）。
 * @note **内部工作区算完 → 最后一次性提交**（22 篇 §3.1 通则；26 篇 A-171 的
 *       **P2** 循环内逐分量写 + **P3** 把调用方缓冲交给下层写）：梯度先算进**层内
 *       Arena 工作区**，NaN/Inf 判定也在工作区上做，全部通过后才**一次性**复制给
 *       调用方的 `g` ⇒ **失败路径不写 `g` / `err`**（调用方的缓冲逐字节保持原值，
 *       不会读到"半成品"）。
 * @note **回调码算失败路径**（22 篇 §3.1 通则的落点）：解析梯度回调
 *       （`obj->gradient`）返回**非 `XM_OK`** 时，本入口**原样传播**该状态码
 *       （01 篇 §6 禁吞错）⇒ 返回码**非 `XM_OK`** ⇒ 这**就是**失败路径 ⇒ 按
 *       通则**不写** `g` / `err`（调用方的缓冲逐字节保持原值）。★ 与「梯度算得
 *       出来就写」的直觉相反：回调一报错，梯度就是**没有**（不是"算了一半"）。
 * @note ⇒ **解析梯度回调收到的是层内工作区，不是调用方的 `g`**（与
 *       `XmOptim_CheckGradient` 内的 `gAna` 同款）：回调**不得**依赖 `g` 的原值
 *       （它是 `[out]` 出参，必须**填满**，不得累加）。
 * @warning 复步长**要求目标函数在该点解析**：`abs` / `max` / `min` / 比较 / 分支会
 *          使虚部丢失或失真 ⇒ 此时结果**不可信**。用 `XmOptim_CheckGradient` 做
 *          一致性自检可在求解前发现。
 * @see XmOptim_CheckGradient, XmOptim_GradSourceSupported
 */
XmStatus XmOptim_Gradient(const XmOptimObjective* obj, const double* x, int64_t n, double* g,
                           XmErrBound* err);

/**
 * @brief 梯度一致性自检（解析梯度 vs 复步长参考梯度）。[STABLE]
 * @param[in]  obj   目标描述；**必填**；须 `gradSource == XM_GRAD_ANALYTIC` 且
 *                   `evaluate` 与 `evaluateC` 均非空。
 * @param[in]  x     决策变量点；长度 n；**必填**。
 * @param[in]  n     决策变量维数；必须等于 `obj->n`。
 * @param[in]  tol   相对差阈值；须 > 0（解析梯度与参考梯度的相对差超过它 ⇒ 不一致）。
 * @param[out] check 自检诊断量；**必填**；失败时不写。
 * @return XmStatus 一致返回 XM_OK。
 * @retval XM_BAD_PARAM   参数为空 / `tol` 非正 / 维度不符 / `structSize` 不匹配 /
 *                         回调缺失。
 * @retval XM_UNSUPPORTED `gradSource != XM_GRAD_ANALYTIC`（含 `XM_GRAD_AUTO`）；或
 *                         复步长与实步长**不一致** ⇒ 目标函数在该点**不可解析**
 *                         （`abs` / `max` / `min` / 比较 / 分支的典型症状），
 *                         本层**显式拒绝**而不给出错误导数（09 篇 §6 锚点 7）。
 * @retval XM_OOM         层内临时工作区（三条梯度向量）申请失败。
 * @note **失败路径不写 `check`**（22 篇 §3.1）。
 * @note **回调码算失败路径**（同 `XmOptim_Gradient` 的口径）：目标 / 复数求值 /
 *       解析梯度回调返回**非 `XM_OK`** 时，本入口**原样传播**该状态码 ⇒ 返回码
 *       **非 `XM_OK`** ⇒ 属**失败路径** ⇒ 按 22 篇 §3.1 **不写** `check`。
 * @note 相对差口径：`relDiff = ‖g_analytic − g_ref‖_inf / max(1, ‖g_ref‖_inf)`；
 *       `g_ref` 是复步长参考梯度。
 * @note 判定"不可解析"的依据是**复步长与中心差分不一致**（相对差 > 1e-5；中心差分
 *       的截断 O(h²) ≈ 1e-10、舍入 O(eps/h) ≈ 1e-11 ⇒ 1e-5 是保守阈）。
 * @note **判据带噪声地板**：中心差分自身的舍入噪声 ≈ eps·|f|/h，**与梯度大小无关**
 *       ⇒ 实际判据是 `|g_ref − g_fd| > 1e-5·max(|g_ref|,|g_fd|) + 8·eps·|f|/h`；
 *       少了这条地板，**驻点**（梯度 ≈ 0）处的纯噪声会被误判成"目标函数不可解析"。
 * @see XmOptim_Gradient
 */
XmStatus XmOptim_CheckGradient(const XmOptimObjective* obj, const double* x, int64_t n, double tol,
                                XmOptimGradientCheck* check);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_OPTIM_OBJECTIVE_H */
