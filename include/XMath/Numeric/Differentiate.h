/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Differentiate.h
 *  模块:   numeric（L6 数值方法） / diff（数值微分）
 *  职责:   数值微分三后端：复步长、Richardson 外推、Chebyshev 拟合求导；
 *          截断误差与舍入误差的分离，以及「调用方给导数界 ⇒ 升级为真上界」
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 复步长遇非解析函数必须失败而非给错值**：复步长的有效性依赖被微
 *      函数**解析**（`abs`/`max`/`min`/比较/分支一律失效）。调用方声明
 *      `analytic = 0` 时库**拒绝**复步长并返回 `XM_UNSUPPORTED`，**不得**静默
 *      切换后端——静默换后端会让精度契约名不副实（10 篇 §4.7）。
 *
 *      **R2 「调用方给导数界 ⇒ 升级为真上界」要按后端分别落实**：截断误差的
 *      领头项因后端而异——复步长的**渐近领头项**是 **h²·f'''/6**（不是 f''），
 *      有限差分的领头项是 **h·f''/2**。两个界各有各的用处，缺一不可：
 *      · `fddBound`（|f''| 界）⇒ 给出**严格**的一阶截断上界 `h·|f''|/2`
 *        （Taylor 余项定理；复步长用 Cauchy 余项形式同样严格）⇒ `cert` 可
 *        升为 `XM_CERT_BOUNDED`；
 *      · `fdddBound`（|f'''| 界）⇒ 给出复步长截断的**渐近领头项量级**
 *        `h²·|f'''|/6`（**估计**，更高阶项被略去 ⇒ 不是上界）。
 *      给不出对应界时，截断误差只给**估计**，`cert` 恒为 `XM_CERT_UNVERIFIED`。
 *
 *      **R2.1 Richardson 路径的 BOUNDED 只在 `levels = 1` 成立**：`levels = 1`
 *      取的是**未外推**的一阶前向差商 `(f(x+h) − f(x))/h` ⇒ Taylor 余项定理给出
 *      严格界 `h·|f''|/2`；`levels ≥ 2` 的值**一律是外推值**（领头项
 *      `h^{levels+1}·f^{(levels+2)}`）⇒ 需要更高阶导数界 ⇒ `cert` 恒为
 *      `XM_CERT_UNVERIFIED`（**不给假的 BOUNDED**）。
 *
 *      **R3 估计与上界分字段**：与求积族同款，`err` 只承载可算的上界（含调用
 *      方提供的导数界所导出的真上界），截断误差的**估计**走 `errEstimateAbs`。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、numeric/quadrature、numeric/chebyshev
 *          （取三个上界宏）
 *  导出:   XmDiffMethod、XmNumericEvalC、XmDiffOptions、XmDiffResult、
 *          XmNumeric_Derivative、XmNumeric_DerivativeC
 *  不变量: 成功时 result->err.abs 恒为有限非负值；result->cert 为
 *          XM_CERT_BOUNDED 当且仅当「调用方提供了该后端所需的导数界」
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O605：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：文档化 `n`（≤ 1 048 576）
 *                             与 `chebNodes`（≤ 1024）的上限（越界在分配之前
 *                             判红 ⇒ 分配失败被限制在有界的小额申请上，25 篇 §3）
 *      2026-10-23  rev3  W18（负责人裁定二 / 三）：规范性说明中的裸数字改写为
 *                             公共宏名（XM_NUMERIC_MAX_WORK_ELEMS / _NODES，定义在
 *                             numeric/chebyshev）；并按裁定二订正 rev2 条目「分配失败
 *                             不可达」的措辞（① **不承诺**字面返回 `XM_OOM`）
 *      2026-10-25  rev4  W-N6a（22 篇 §3.1 出参失败契约；28 篇 D-105）：补登记
 *                             失败路径的出参口径——「E1 具名例外」只覆盖
 *                             `XM_OVERFLOW` 写需求数；其余失败码**不写任何出参**
 *                             （含 `result->deriv` 的**内容**）；`cert` 字段补
 *                             「失败时不写」；`n` 补「仅在 XM_OK / XM_OVERFLOW
 *                             时有意义」。**签名与结构体布局逐字节未变** ⇒ 零 ABI 漂移
 *============================================================================*/
#ifndef XMATH_NUMERIC_DIFFERENTIATE_H
#define XMATH_NUMERIC_DIFFERENTIATE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Chebyshev.h"
#include "XMath/Numeric/Quadrature.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 数值微分后端（枚举即 ABI；值一经发布不改）
typedef enum XmDiffMethod {
    XM_DIFF_COMPLEX_STEP = 0, ///< 复步长：单次求值、无相消、O(h²) 截断
    XM_DIFF_RICHARDSON   = 1, ///< Richardson 外推（要求误差是 δ 的幂次单项式）
    XM_DIFF_CHEBYSHEV    = 2  ///< Chebyshev 拟合求导（谱精度；需 O(n) 次求值）
} XmDiffMethod;

/**
 * @brief 复数入参求值回调（复步长后端专用）。[STABLE]
 * @param[in]  xr       实部数组（长度 n）。
 * @param[in]  xi       虚部数组（长度 n）。
 * @param[in]  n        点数（> 0）。
 * @param[out] fr       函数值实部输出（长度 n）。
 * @param[out] fi       函数值虚部输出（长度 n）。
 * @param[in]  userData 调用方上下文（原样回传）。
 * @return XmStatus 成功返回 XM_OK。
 * @note 回调须**正确**求出 f(x + i·xi) 的虚部（例如用复数运算传播虚部）⇒
 *       虚部若由实部相减得到，相消会让复步长的「无相消」优势荡然无存。
 */
typedef XmStatus (*XmNumericEvalC)(const double* xr, const double* xi, int64_t n, double* fr,
                                    double* fi, void* userData);

/**
 * @brief 数值微分选项与问题描述（版本化结构；调用方必须填 `structSize`）。[STABLE]
 * @note 求导点与点数放在本结构里：22 篇 §3 的「参数 ≤ 5 个」是必须级
 *       （已登记为待裁项交负责人裁定）。
 */
typedef struct XmDiffOptions {
    uint32_t      structSize; ///< 调用方必须填 sizeof(XmDiffOptions)
    double        h;          ///< 步长；<= 0 ⇒ 用方法默认
    double        fddBound;   ///< |f''| 上界；<= 0 表示不提供（截断只给估计）
    double        fdddBound;  ///< |f'''| 上界；<= 0 表示不提供（截断只给估计）
    const double* x;          ///< 求导点数组（长度 n）；不可为 NULL
    int32_t       levels;     ///< Richardson 层数：**1 = 未外推**的一阶前向差商
                               ///<（此时 |f''| 界给出严格上界 h·|f''|/2 ⇒ cert =
                               ///< BOUNDED）；≥2 = 在 levels+1 个差商上做 levels 次
                               ///< Richardson 外推（截断领头项 h^{levels+1}·f^{(levels+2)}
                               ///< ⇒ cert = UNVERIFIED）；<= 0 ⇒ 默认 4
    int32_t       chebNodes;  ///< Chebyshev 拟合节点数；<= 0 ⇒ 默认 32；
                               ///< **上限 XM_NUMERIC_MAX_NODES**（超出 ⇒ XM_BAD_PARAM，见下 @note）
    int64_t       n;          ///< 求导点数；> 0；**上限 XM_NUMERIC_MAX_WORK_ELEMS**（超出 ⇒ XM_BAD_PARAM）
    uint8_t       method;     ///< XmDiffMethod；取值须落在枚举内
    uint8_t       analytic;   ///< 1 = 调用方声明被微函数解析（复步长的前提）
    uint8_t       reserved[6];///< 保留；调用方必须置 0
} XmDiffOptions;

/**
 * @brief 数值微分结果（版本化结构；调用方必须填 `structSize`）。[STABLE]
 */
typedef struct XmDiffResult {
    uint32_t   structSize;     ///< 调用方必须填 sizeof(XmDiffResult)
    double*    deriv;           ///< 导数输出（**调用方提供**；长度 n）；**失败时不写**
    int64_t    derivCap;        ///< deriv 的容量（元素个数）；< n ⇒ XM_BAD_PARAM
    int64_t    n;               ///< 导数分量数（**仅**在 XM_OK 或 XM_OVERFLOW 时有意义）
    XmErrBound err;             ///< 误差**上界**；失败时不写
    double     errEstimateAbs;  ///< 截断误差**估计**（**非上界**）；失败时不写
    XmCert     cert;            ///< BOUNDED（给了对应导数界）/ UNVERIFIED；失败时不写
    uint8_t    reserved[4];     ///< 保留；调用方必须置 0
} XmDiffResult;

/**
 * @brief 实值函数的数值微分。[STABLE]
 * @param[in]  opt    选项与求导点；不可为 NULL。
 * @param[in]  f      实值函数回调；不可为 NULL。
 * @param[in]  userData 回调上下文（原样回传）。
 * @param[out] result 结果；失败时**不写任何字段**（22 篇 §3.1 的通则）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM opt / f / result 为空；structSize 不匹配；n <= 0；
 *                x 或 result->deriv 为空；**n > XM_NUMERIC_MAX_WORK_ELEMS；
 *                chebNodes > XM_NUMERIC_MAX_NODES**。
 * @retval XM_OVERFLOW result->derivCap 不足（此时写入 result->n = 所需元素数，
 *                调用方扩容后重试）。
 * @retval XM_UNSUPPORTED 请求复步长（该路径需复数求值能力，请用
 *                XmNumeric_DerivativeC）。
 * @retval XM_NUMERIC 求值过程中出现 NaN / ±Inf。
 * @note **失败路径的出参口径（22 篇 §3.1）**：除 `XM_OVERFLOW` 写需求数
 *       （E1 具名例外）外，**任何失败码都不写任何出参**——包括
 *       `result->deriv` 的**内容**（不是只写 `result` 结构的字段）⇒ 失败后
 *       `deriv` 的每个元素逐位等于调用方原值（不留下半成品）。实现口径是
 *       「层内工作区算完 → 最后一次性提交」。
 * @note **两个上限是「分配失败必须被处理」的落点**：`n` 决定复步长的 4 块 n 元
 *       缓冲与 Richardson 的 n·(levels+1) 块取样点缓冲，`chebNodes` 决定 O(n²)
 *       的拟合节点生成 ⇒ 上界让分配量有**可证上界** ⇒ 超出上界在**分配之前**
 *       就被判红（`XM_BAD_PARAM`）⇒ 分配失败被限制在**有界的小额申请**上
 *       （25 篇 §3；28 篇 D-45 ①「有界分配」；⚠ 裁定二：① **不承诺**字面返回
 *       `XM_OOM`）。无上限时这两个字段就是内存放大器。
 * @note **`err` 只含可算的上界**：舍入（E1）+ 调用方提供的 |f''| 界导出的
 *       **真截断上界**（`h·|f''|/2`）；给不出导数界时截断部分只进
 *       `errEstimateAbs`。
 * @note **有效上界取宽松者**：按 03 篇 §3.1 的 D-22 裁定，用
 *       `max(err.abs, err.rel·|value|)` 判「误差是否落在界内」。
 * @see XmNumeric_DerivativeC, XmDiffOptions
 */
XmStatus XmNumeric_Derivative(const XmDiffOptions* opt, XmNumericEval f, void* userData,
                                XmDiffResult* result);

/**
 * @brief 复值求值能力下的数值微分（复步长后端）。[STABLE]
 * @param[in]  opt    选项与求导点；不可为 NULL。
 * @param[in]  fc     复数求值回调；不可为 NULL。
 * @param[in]  userData 回调上下文（原样回传）。
 * @param[out] result 结果；失败时**不写任何字段**（22 篇 §3.1 的通则）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM opt / fc / result 为空；structSize 不匹配；n <= 0；
 *                x 或 result->deriv 为空；**n > XM_NUMERIC_MAX_WORK_ELEMS；
 *                chebNodes > XM_NUMERIC_MAX_NODES**。
 * @retval XM_OVERFLOW result->derivCap 不足（此时写入 result->n = 所需元素数，
 *                调用方扩容后重试）。
 * @retval XM_UNSUPPORTED analytic = 0（调用方声明被微函数非解析 ⇒ 复步长失效），
 *                或方法不是复步长（复值回调只服务复步长；其余后端请用
 *                XmNumeric_Derivative）。
 * @retval XM_NUMERIC 求值过程中出现 NaN / ±Inf。
 * @note **失败路径的出参口径（22 篇 §3.1）**：除 `XM_OVERFLOW` 写需求数
 *       （E1 具名例外）外，**任何失败码都不写任何出参**——包括
 *       `result->deriv` 的**内容**（不是只写 `result` 结构的字段）⇒ 失败后
 *       `deriv` 的每个元素逐位等于调用方原值（不留下半成品）。
 * @note **上限的语义与实值入口相同**（见 `XmNumeric_Derivative` 的 @note）：
 *       `n` 决定四块 n 元工作区，`chebNodes` 决定 O(n²) 的节点生成 ⇒ 分配量
 *       有**可证上界** ⇒ 超出上界在**分配之前**就被判红 ⇒ 分配失败被限制在**有界的小额申请**上（25 篇 §3；28 篇 D-45 ①；⚠ 裁定二：① **不承诺**字面返回 `XM_OOM`）。
 * @note 复步长的**渐近**截断领头项是 **h²·f'''/6** ⇒ `fdddBound` 给出的是
 *       该领头项的量级（**估计**）；`fddBound` 给出的是**严格**的一阶截断上界
 *       `h·|f''|/2` ⇒ 给了它 `cert` 才为 `XM_CERT_BOUNDED`。
 * @see XmNumeric_Derivative
 */
XmStatus XmNumeric_DerivativeC(const XmDiffOptions* opt, XmNumericEvalC fc, void* userData,
                                XmDiffResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMERIC_DIFFERENTIATE_H */
