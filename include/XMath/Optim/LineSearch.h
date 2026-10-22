/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   LineSearch.h
 *  模块:   optim（L5 优化） / linesearch（线搜索三形态）
 *  职责:   Armijo 单调 / 强 Wolfe / 非单调 Armijo 三种线搜索与抛物线插值
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 抛物线插值必须层内自实现**：二次模型的极小点求解约二十行，复用 L6 的
 *      插值设施就是**向上依赖**（L6 在 L5 之后，24 篇 §2 的 `Optim/` 行已把
 *      `Numeric/` 从依赖面删掉）⇒ 本层在 `src/Optim/LineSearch.cpp` 内自实现。
 *      若上游将来裁定 L5→L6 合法，该实现可整体平移到 L6 共享设施（**内部实现
 *      替换，不动 ABI**）——与 09 篇 §3 的登记同款。
 *
 *      **R2 非单调线搜索的必要性**：单调线搜索要求 φ 严格下降；当 φ 在解附近有平台
 *      或含数值噪声时，单调要求可能**永远无法满足** ⇒ 线搜索失败 ⇒ 被误判为"不
 *      收敛"。非单调允许在有限窗口内接受小幅上升，代价是失去单调性带来的全局收敛
 *      保证（09 篇 §4.4）。
 *
 *      **R3 步长下界是硬闸**：区间无限细分会让"线搜索失败"变成"永不返回" ⇒ 触下界
 *      即判失败，返回 `XM_CONVERGENCE`（01 篇 §8「迭代类算法有最大迭代数与最小步长
 *      下限；超限返回 XM_CONVERGENCE」），调用方据此置停止原因
 *      `XM_STOP_LINE_SEARCH_FAIL`。
 *
 *      **R4 求值次数必须可数**：线搜索的每次试探求值都计入 `evaluations`（09 篇
 *      §4.1）⇒ 本层在 `XmOptimLineSearchResult::evaluations` 里回报本次搜索消耗的
 *      求值次数。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status
 *  导出:   XmLineSearchKind、XmOptimLineEval、XmOptimLineSearchOpts、
 *          XmOptimLineSearchResult、XmOptim_LineSearch
 *  不变量: ① 成功返回的 α 必满足对应形态的接受条件（Armijo / 强 Wolfe / 非单调
 *          Armijo）；② 触步长下界 ⇒ 返回 XM_CONVERGENCE 且**不写** result；
 *          ③ 失败路径不写 result / err（22 篇 §3.1）
 *  线程:   immutable（纯函数；回调自身的线程安全由调用方负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第二批 —— 线搜索三形态）
 *============================================================================*/
#ifndef XMATH_OPTIM_LINESEARCH_H
#define XMATH_OPTIM_LINESEARCH_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 线搜索形态（枚举即 ABI；值一经发布不改）。[STABLE]
 */
typedef enum XmLineSearchKind {
    XM_LS_ARMIJO       = 0, ///< 单调 Armijo：`φ(α) <= φ(0) + c1·α·φ'(0)`
    XM_LS_STRONG_WOLFE = 1, ///< 强 Wolfe：`φ(α) <= φ(0) + c1·α·φ'(0)` **且** `|φ'(α)| <= c2·|φ'(0)|`
    XM_LS_NONMONOTONE  = 2  ///< 非单调 Armijo：`φ(α) <= max{φ(α_k),…,φ(α_{k−m})} + c1·α·φ'(0)`
} XmLineSearchKind;

/**
 * @brief 线搜索的探测函数：求 φ(α) 与 φ'(α)。[STABLE]
 * @param[in]  alpha    试探步长；> 0。
 * @param[out] phi      目标函数值 φ(α)；**必填**。
 * @param[out] dphi     导数 φ'(α)；**必填**（三形态的接受条件都要它）。
 * @param[in]  userData 调用方上下文；原样回传。
 * @return XmStatus 成功返回 XM_OK。
 * @note 回调返回的非 XM_OK 状态码被本层**原样传播**（01 篇 §6 禁吞错）。
 * @see XmOptim_LineSearch
 */
typedef XmStatus (*XmOptimLineEval)(double alpha, double* phi, double* dphi, void* userData);

/**
 * @brief 线搜索的参数（版本化；调用方必须填 `structSize`）。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmOptimLineSearchOpts)`**；小于当前尺寸
 *       ⇒ `XM_BAD_PARAM`。
 * @note `reserved` **必须置 0**（非 0 属调用方违约，本层判 `XM_BAD_PARAM`）。
 */
typedef struct XmOptimLineSearchOpts {
    uint32_t      structSize;     ///< 调用方必须填 sizeof(XmOptimLineSearchOpts)
    uint8_t       kind;           ///< XmLineSearchKind
    int64_t       maxIterations;  ///< 试探次数上限；> 0（超限按失败处理）
    double        c1;             ///< Armijo 参数；0 < c1 < c2 < 1（三形态统一约束）
    double        c2;             ///< 强 Wolfe 的曲率参数；0 < c1 < c2 < 1（单调 / 非单调形态下**不参与接受条件**）
    double        alphaInit;      ///< 初始步长；> 0
    double        alphaMin;       ///< 步长下限；> 0（触下界即判失败）
    double        alphaMax;       ///< 步长上限；>= alphaMin
    int64_t       historyWindow;  ///< 非单调窗口长度 m；>= 0（0 ⇒ 单调退化）
    const double* phiHistory;     ///< 非单调窗口内的历史 φ 值；可为 NULL（⇒ 参考水平取 φ(0)）
    int64_t       phiHistoryCount;///< 实际提供的历史条目数；>= 0
    uint8_t       reserved[7];    ///< 保留；必须置 0
} XmOptimLineSearchOpts;

/**
 * @brief 线搜索的结果（版本化；调用方必须填 `structSize`）。[STABLE]
 * @note 失败路径**不写**本结构（22 篇 §3.1）⇒ 求值次数请由调用方在自己的探测
 *       回调里计数。
 */
typedef struct XmOptimLineSearchResult {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmOptimLineSearchResult)
    uint8_t  converged;  ///< 1 = 找到满足接受条件的步长
    double   alpha;      ///< 找到的步长 α
    double   phi;        ///< 该步长下的 φ(α)
    double   dphi;       ///< 该步长下的 φ'(α)
    int64_t  evaluations;///< 本次搜索消耗的探测求值次数（含 φ(0) 的一次）
    uint8_t  reserved[7];///< 保留；必须置 0
} XmOptimLineSearchResult;

/**
 * @brief 执行一次线搜索（三种形态）。[STABLE]
 * @param[in]  opts   线搜索参数；**必填**；须 `kind` 为合法枚举值。
 * @param[in]  eval   探测函数；**必填**。
 * @param[in]  userData 调用方上下文；原样回传给 `eval`。
 * @param[out] result 结果；**必填**；失败时不写。
 * @param[out] err    误差界出参；**必填**；成功时恒填 `+inf / +inf`。
 * @return XmStatus 找到可接受步长返回 XM_OK。
 * @retval XM_BAD_PARAM   参数为空 / `structSize` 不匹配 / `reserved` 非 0 /
 *                         `c1`、`c2`、步长参数非法 / `kind` 非法。
 * @retval XM_CONVERGENCE 触步长下界或试探次数上限 ⇒ **线搜索失败**（调用方据此置
 *                         停止原因 `XM_STOP_LINE_SEARCH_FAIL`）。
 * @retval XM_DOMAIN      探测回调报告定义域外（状态码**原样传播**）。
 * @retval XM_NUMERIC     求值过程中产生 NaN / Inf（03 篇 §5）。
 * @note **接受条件**（见 `XmLineSearchKind`）：单调 Armijo 用 φ(0) 作参考水平；
 *       非单调 Armijo 用 `max{历史 φ 值}` 作参考水平（历史为空 ⇒ 退化为单调）；
 *       强 Wolfe 同时要求 Armijo 条件与曲率条件。
 * @note **抛物线插值**：候选步长由 φ(0)、φ'(0)、φ(α₁) 拟合的二次模型的极小点给出；
 *       候选越界或使区间不再收缩时**退回二分** ⇒ 区间长度单调收缩，搜索必然终止。
 * @note **`err` 恒为 `+inf / +inf`**（03 篇 §3.3 的"双重未知"出口）：步长本身没有
 *       可计算的误差上界。
 * @warning `XM_LS_STRONG_WOLFE` 要求探测函数给出**可靠**的 φ'；φ' 不可靠时接受
 *          条件形同虚设。
 * @see XmOptimLineSearchOpts
 */
XmStatus XmOptim_LineSearch(const XmOptimLineSearchOpts* opts, XmOptimLineEval eval, void* userData,
                             XmOptimLineSearchResult* result, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_OPTIM_LINESEARCH_H */
