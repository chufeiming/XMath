/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Quadrature.h
 *  模块:   numeric（L6 数值方法） / quad（求积）
 *  职责:   一维求积：固定 Gauss–Legendre、全局自适应（嵌套 Gauss 对）与
 *          Clenshaw–Curtis 插值型求积；误差估计与误差上界分字段承载
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 「上界」与「估计」必须分字段，这是本层与生态最大的分歧点**：生态里
 *      的求积器只给「我估误差是 1e-12」（估计），而 03 篇 §3.1 规定
 *      `XmErrBound` 的语义是**上界**且「实现不得给出无依据的界」。自适应求积的
 *      离散化误差**不可认证**（QUADPACK 的规则差依赖被积函数的正则性假设）⇒
 *      把估计塞进 `err` 就是违规；把估计藏起来又违反 01 篇 §9 第 5 条（阴性
 *      结论也要报）⇒ **类型层面分离**：`err` 只承载**可算的 E1 舍入上界**，
 *      离散化估计走 `errEstimateAbs` / `errEstimateRel`（10 篇 §4.9）。
 *
 *      **R2 失败不写出参，且结果原子提交**：分治触顶（层数/求值次数）返回
 *      `XM_CONVERGENCE` 且**不写** `result` 的任何字段——调用方可安全复用上
 *      一次的缓冲（22 篇 §3.1）。求积的结果只在**完全结束后一次写入**。
 *
 *      **R3 规则由调用方选，库不猜**：四条规则（GL / tanh-sinh / 自适应 /
 *      Clenshaw–Curtis）**均已落地**；**绝不**静默换一个规则（静默换后端会让
 *      精度契约名不副实，10 篇 §4.3）⇒ 未知规则值判 `XM_BAD_PARAM`。
 *
 *      **R4 Gauss 规则生成器是 L6 的唯一实现点（D-26）**：Gauss–Legendre 的
 *      节点/权生成只在本层实现一次；上层（如 L7 的 Bessel / 正交热路径）**必须
 *      向下调用** `XmNumeric_GaussLegendreRule`，不得另写一份生成器——两份实现
 *      就是两份可能漂移的数值口径（00 篇 §3.2 的单一实现点原则；10 篇锚点 20
 *      后半「L7 内无第二份节点生成实现」）。本头提供 f64 / f32 两族入口：
 *      上层可按自己的精度档选，避免「为了性能在下游再抄一份」。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、numeric/chebyshev（取三个上界宏）
 *  导出:   XmQuadRule、XmNumericEval、XmQuadOptions、XmQuadResult、
 *          XmNumeric_QuadOptsInit、XmNumeric_Integrate、
 *          XmNumeric_GaussLegendreRule、XmNumeric_GaussLegendreRuleF
 *  不变量: 成功时 result->err.abs 恒为有限非负值（E1 部分恒可算）；
 *          result->errEstimateAbs 恒 >= 0；result->cert 恒为 XM_CERT_UNVERIFIED；
 *          失败时 result 的任何字段都不被改写；
 *          Gauss 规则生成成功时节点严格在 (−1,1) 内、权全为正、Σw = 2
 *  线程:   reentrant（无共享可变状态；节点由确定性算法现场生成）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O601：L6 数值方法层首批落地）
 *      2026-10-21  rev2  W6-O606（D-26）：公开 Gauss–Legendre 节点/权生成器
 *                             （f64 + f32），本层成为该算法的唯一实现点
 *      2026-10-23  rev3  W18（D-45 ①「有界分配」）：文档化 `maxSubdiv` 与
 *                             `nBreakpoints` 的计数上限（65 536）——越界在分配
 *                             之前判红 ⇒ 分配失败被限制在有界的小额申请上
 *                             （25 篇 §3）
 *      2026-10-23  rev4  W18（负责人裁定二 / 三）：规范性说明中的裸数字改写为
 *                             公共宏名（XM_NUMERIC_MAX_NODES / _SEGMENTS，定义在
 *                             numeric/chebyshev）；并按裁定二订正 rev3 条目「分配失败
 *                             不可达」的措辞（① **不承诺**字面返回 `XM_OOM`）
 *      2026-10-23  rev5  R7-WB（L6 补齐 tanh-sinh 求积）：`XM_QUAD_TANH_SINH`
 *                             从「本版未实现」改为**已落地**（内核 `TanhSinh.cpp`）：
 *                             ① `order` 在该规则下的语义改为**层数**（默认 6 /
 *                             上限 16）；② `XmQuadResult.err` 的口径改为**按规则
 *                             不同**（tanh-sinh 另含尾项截断上界与层间差）；
 *                             ③ `cert` 的口径改为**按规则不同**（tanh-sinh 给
 *                             `XM_CERT_BOUNDED` / `XM_CERT_INCONCLUSIVE`）；
 *                             ④ `XM_CONVERGENCE` 的触发条件补入「tanh-sinh 的
 *                             层数用尽且层间差仍在改善」。
 *                             **枚举值不变 ⇒ 枚举 ABI 零漂移**；结构体字段与
 *                             sizeof 亦不变 ⇒ 布局零漂移（只有注释变）
 *      2026-10-23  rev6  R7-WB：tanh-sinh 的层数上限**由静默夹取改为越界判红**
 *                             （`order` > 16 ⇒ `XM_BAD_PARAM`）——静默把 100 层
 *                             夹成 16 层会让调用方误判自己跑的层数（10 篇 §4.3）。
 *                             **只改注释 ⇒ ABI 零漂移**
 *============================================================================*/
#ifndef XMATH_NUMERIC_QUADRATURE_H
#define XMATH_NUMERIC_QUADRATURE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Chebyshev.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 求积规则（枚举即 ABI；值一经发布不改）
typedef enum XmQuadRule {
    XM_QUAD_GL_FIXED  = 0, ///< 固定高阶 Gauss–Legendre（节点权可缓存）
    XM_QUAD_TANH_SINH = 1, ///< 双指数（端点奇异 / 无穷区间 / 超高精度）
    XM_QUAD_ADAPTIVE  = 2, ///< 全局自适应（嵌套 Gauss 对 + 最大误差优先分治）
    XM_QUAD_CLENSHAW  = 3  ///< Clenshaw–Curtis（插值型，与 Chebyshev 生成器同源）
} XmQuadRule;

/**
 * @brief 被积函数求值回调（向量化形态）。[STABLE]
 * @param[in]  x        求值点数组（长度 n）。
 * @param[in]  n        点数（> 0）。
 * @param[out] fx       函数值输出（长度 n）。
 * @param[in]  userData 调用方上下文（原样回传）。
 * @return XmStatus 成功返回 XM_OK。
 * @note 回调返回非 `XM_OK` ⇒ 库**立即中止并原样传播**该状态码（01 篇 §6 禁吞错），
 *       **不**改写成 `XM_NUMERIC`。
 */
typedef XmStatus (*XmNumericEval)(const double* x, int64_t n, double* fx, void* userData);

/**
 * @brief 求积选项（版本化结构；调用方必须填 `structSize`）。[STABLE]
 * @note 字段**全部**被实现消费（门禁 G9「死选项」）：任何被调用方填了却从不
 *       被读的字段都是数学库的高发缺陷（用户设了 `maxEvals` 却被硬编码覆盖，
 *       编译通过、测试全绿、结果照出）。
 * @note 区间端点放在本结构里而非独立形参：22 篇 §3 的「参数 ≤ 5 个」是必须级，
 *       而 10 篇 §2.1 的提案签名有 6 个形参 ⇒ 端点并入选项结构（提案本身
 *       声明为「冻结前的提案」）。已登记为待裁项交负责人裁定。
 */
typedef struct XmQuadOptions {
    uint32_t      structSize;   ///< 调用方必须填 sizeof(XmQuadOptions)
    double        absTol;       ///< 绝对容差；> 0（<= 0 ⇒ XM_BAD_PARAM）
    double        relTol;       ///< 相对容差；> 0（<= 0 ⇒ XM_BAD_PARAM）
    double        a;            ///< 区间下端点（可为 ±Inf；NaN ⇒ XM_BAD_PARAM）
    double        b;            ///< 区间上端点（可为 ±Inf；NaN ⇒ XM_BAD_PARAM）
    int64_t       maxSubdiv;    ///< 最大分治**子区间数**；> 0（超限 ⇒ XM_CONVERGENCE）
                                 ///< **上限 XM_NUMERIC_MAX_SEGMENTS**（超出 ⇒ XM_BAD_PARAM，见下 @note）
    int64_t       maxEvals;     ///< 最大函数求值次数；> 0（超限 ⇒ XM_CONVERGENCE）
    int64_t       order;        ///< 规则阶数（GL：节点数；<= 0 用默认 32；**上限 XM_NUMERIC_MAX_NODES**）
                                 ///< ⚠ **tanh-sinh 规则的语义不同**：`order` = **层数**
                                 ///< （<= 0 用默认 6；**上限 16，超出 ⇒ XM_BAD_PARAM**）—— 层数越多，步长越细、
                                 ///< 误差指数下降，但超过 f64 舍入地板后只会变差。
    const double* breakpoints;  ///< 用户给定奇点（升序、严格在 (a,b) 内）；可为 NULL
    int64_t       nBreakpoints; ///< 奇点个数；<= 0 表示无；**上限 XM_NUMERIC_MAX_SEGMENTS**（超出 ⇒ XM_BAD_PARAM）
    uint8_t       rule;         ///< XmQuadRule；取值须落在枚举内
    uint8_t       reserved[7];  ///< 保留；调用方必须置 0
} XmQuadOptions;

/**
 * @brief 求积结果（版本化结构；调用方必须填 `structSize`）。[STABLE]
 */
typedef struct XmQuadResult {
    uint32_t   structSize;     ///< 调用方必须填 sizeof(XmQuadResult)
    double     value;          ///< 积分值；失败时不写
    XmErrBound err;            ///< 误差**上界**；失败时不写
                               ///< ⚠ 口径**按规则不同**：GL / 自适应 / Clenshaw–Curtis
                               ///< 只含 E1 舍入上界；**tanh-sinh** 另含「双指数尾项
                               ///< 截断上界」与「层间差（收敛证据）」⇒ 见
                               ///< `XmNumeric_Integrate` 的 `@note`。
    double     errEstimateAbs; ///< 离散化误差**估计**（绝对口径，**非上界**）；失败时不写
    double     errEstimateRel; ///< 离散化误差**估计**（相对口径，**非上界**）；失败时不写
    int64_t    evals;          ///< 被积函数求值次数；失败时不写
    int64_t    subdivisions;   ///< 实际分治子区间数；失败时不写
    XmCert     cert;           ///< 可判定性：GL / 自适应 / Clenshaw–Curtis 恒为
                               ///< XM_CERT_UNVERIFIED（离散化误差不可认证）；
                               ///< **tanh-sinh** 为 XM_CERT_BOUNDED（尾项可证且层间差
                               ///< 已进容差）或 XM_CERT_INCONCLUSIVE（尾项不可证 /
                               ///< 收敛证据不足）
    uint8_t    reserved[4];    ///< 保留；调用方必须置 0
} XmQuadResult;

/**
 * @brief 填入求积选项的默认值。[STABLE]
 * @param[out] opt 选项结构（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM opt 为空指针。
 * @note 默认值：`rule = XM_QUAD_ADAPTIVE`、`absTol = relTol = 1e-12`、
 *       `a = 0`、`b = 1`（默认区间 [0,1]）、`maxSubdiv = 20`、
 *       `maxEvals = 100000`、`order = 0`（⇒ 32 点）、
 *       `breakpoints = NULL`、`nBreakpoints = 0`、`reserved` 全 0。
 * @see XmNumeric_Integrate
 */
XmStatus XmNumeric_QuadOptsInit(XmQuadOptions* opt);

/**
 * @brief 一维求积。[STABLE]
 * @param[in]  opt    选项（含区间端点 a / b）；可为 NULL（等价全默认）。
 * @param[in]  f      被积函数回调；不可为 NULL。
 * @param[in]  userData 回调上下文（原样回传）。
 * @param[out] result 结果；失败时**不写任何字段**。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM opt 的 structSize 不匹配；容差非正；f / result 为空；
 *                端点为 NaN；奇点不在区间内或非严格递增；规则阶数 > XM_NUMERIC_MAX_NODES；
 *                **分治子区间数 > XM_NUMERIC_MAX_SEGMENTS；奇点个数 > XM_NUMERIC_MAX_SEGMENTS**；
 *                **tanh-sinh 的层数（order）> 16 ⇒ XM_BAD_PARAM（越界即判红，不静默夹取）**。
 * @retval XM_DOMAIN 区间端点次序错（a >= b）。
 * @retval XM_CONVERGENCE 分治触顶（层数或求值次数）或单点区间不收敛；**tanh-sinh**
 *                的层数用尽且层间差仍在改善（迭代未收敛，03 篇 §5.1.1）。
 * @retval XM_UNSUPPORTED 规则与区间形态不相容（Clenshaw–Curtis 不支持无穷端点）。
 * @retval XM_NUMERIC 求值过程中出现 NaN / ±Inf（回调返回的非 XM_OK 原样传播）。
 * @note **两个计数上限（`maxSubdiv` ≤ XM_NUMERIC_MAX_SEGMENTS、`nBreakpoints` ≤
 *       XM_NUMERIC_MAX_SEGMENTS）是「分配失败必须被处理」的落点**：它们决定自适应
 *       分治的**区间缓冲**与本入口的**分段缓冲**的大小 ⇒ 分配量有**可证上界** ⇒
 *       超出上界在**分配之前**就被判红（`XM_BAD_PARAM`）⇒ 分配失败被限制在
 *       **有界的小额申请**上（25 篇 §3；28 篇 D-45 ①「有界分配」；⚠ 裁定二：①
 *       **不承诺**字面返回 `XM_OOM`）。无上限时这两个字段就是内存放大器
 *       （`maxSubdiv` = 10⁹ ⇒ 40 GB 预留 ⇒ 进程终止而不是 `XM_OOM`）。
 * @note **`err` 的口径按规则不同**：GL / 自适应 / Clenshaw–Curtis **只含 E1 舍入
 *       上界**（`γ_{2n}·Σ|f_i|·w_i` 的口径），**不是总误差**；离散化误差在
 *       `errEstimateAbs` / `errEstimateRel` 里，是**估计**不是上界（盒式头 R1、
 *       10 篇 §4.9）。**tanh-sinh 规则**的 `err` 另含两项：① **双指数尾项截断
 *       上界**（有限区间：`(b−a)/2·M·4e^{−π sinh T}`，由权函数的解析衰减推出，
 *       M 取采样到的 |f| 最大值）；② **层间差**（相邻两层积分值之差，在双指数
 *       几何收敛比 ρ < 1/2 下是当前层离散化误差的**上界代理**）⇒ 三者之和是
 *       总误差的**可交代上界**（tanh-sinh 的层间差同时进 `errEstimateAbs`）。
 * @note **tanh-sinh 的 `cert` 语义**：尾项可证（**有限区间**）且层间差已进容差
 *       ⇒ `XM_CERT_BOUNDED`；**无穷区间**（尾项界不可解析证明）或层间差停在
 *       f64 地板而未进容差 ⇒ `XM_CERT_INCONCLUSIVE`（03 篇 §4.1 的诚实出口，
 *       **不猜**）。
 * @note **有效上界取宽松者**：按 03 篇 §3.1 的 D-22 裁定，调用方判「误差是否
 *       落在界内」时用 `max(err.abs, err.rel·|value|)`，**不得**只读 `err.abs`。
 * @note 求值回调返回非 `XM_OK` ⇒ **原样传播**该状态码。
 * @see XmNumeric_QuadOptsInit, XmQuadResult
 */
XmStatus XmNumeric_Integrate(const XmQuadOptions* opt, XmNumericEval f, void* userData,
                              XmQuadResult* result);

/**
 * @brief 生成 Gauss–Legendre 规则的节点与权（f64 档）。[STABLE]
 * @param[in]  n   节点数（1 ≤ n ≤ XM_NUMERIC_MAX_NODES；n = 1 时节点为 {0}、权为 {2}）。
 * @param[out] x   节点输出（长度 n；**升序**；全部严格落在 (−1, 1) 内）。
 * @param[out] w   权输出（长度 n；全部为正；**Σw = 2**）。
 * @param[out] err 误差上界；成功时恒被写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM n < 1 或 n > XM_NUMERIC_MAX_NODES；x / w / err 为空指针。
 * @retval XM_NUMERIC 特征分解未收敛（节点无法生成）。
 * @note **本入口是 L6 的唯一 Gauss 规则实现点（D-26）**：上层若需要 Gauss 规则
 *       的节点与权，**必须向下调用本入口**，不得另写一份生成器——两份实现就是
 *       两份可能漂移的数值口径（00 篇 §3.2；10 篇锚点 20 后半）。
 * @note **上限 XM_NUMERIC_MAX_NODES 是硬约束**：规则生成需要 O(n²) 的特征向量工作区
 *       （f64 档 n = XM_NUMERIC_MAX_NODES 时约 8 MiB），且 f64 下 Gauss 规则的权精度在
 *       n ≳ 10³ 已触底 ⇒ 更大的阶数既无内存安全也无数值意义。
 * @note **`err` 的语义是「与数学真值之差」**：节点与权的真值是**数学节点/权**
 *       （Legendre 多项式的根、闭式权 `2/((1−x²)·P_n'(x)²)`），**不是**「这个
 *       double 自身的舍入」⇒ `err.abs` 必须覆盖「被测节点 − 数学节点」的绝对值，
 *       `err.rel` 覆盖「被测权 − 数学权」的相对值。本实现取 **QL 隐式移位特征
 *       分解的后向稳定性**界（‖ΔJ‖ ≤ c·n²·u ⇒ 特征值即节点的误差 ≤ γ_{10n²}；
 *       特征向量相对误差 ≤ c₂·n·u ⇒ 权的相对误差 ≤ 2·γ_{20n²}）⇒ 保守但有效。
 * @note **逐元素的有效上界**：节点与权是**逐元素**的量，没有单一「值」⇒ 判
 *       「某个元素是否落在界内」时用 `max(err.abs, err.rel·|w_i|)`（`err.rel`
 *       是**权**的相对误差上界）。该界**不是**「用该规则做求积的误差界」
 *       ——后者见 `XmQuadResult.err`。
 * @see XmNumeric_GaussLegendreRuleF, XmNumeric_Integrate
 */
XmStatus XmNumeric_GaussLegendreRule(int32_t n, double* x, double* w, XmErrBound* err);

/**
 * @brief 生成 Gauss–Legendre 规则的节点与权（f32 档）。[STABLE]
 * @param[in]  n   节点数（1 ≤ n ≤ XM_NUMERIC_MAX_NODES；n = 1 时节点为 {0}、权为 {2}）。
 * @param[out] x   节点输出（长度 n；**升序**；全部严格落在 (−1, 1) 内）。
 * @param[out] w   权输出（长度 n；全部为正；**Σw = 2**）。
 * @param[out] err 误差上界；成功时恒被写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM n < 1 或 n > XM_NUMERIC_MAX_NODES；x / w / err 为空指针。
 * @retval XM_NUMERIC 特征分解未收敛（节点无法生成）。
 * @note **f32 档的误差由「收窄到 float」主导**：`err.rel` 至少是 float 的一
 *       次舍入（2⁻²⁵ 量级），比 f64 档大八个数量级 ⇒ 上层用 f32 档时**不可**
 *       沿用 f64 档的精度预期（03 篇 §2.1 的精度分档）。
 * @note **`err` 的语义与 f64 档相同**：「与**数学**真值之差」（节点取自 f64 档后
 *       收窄，数学真值仍是同一个 Legendre 根/闭式权）⇒ 逐元素有效上界仍取
 *       `max(err.abs, err.rel·|w_i|)`。
 * @note 本入口与 `XmNumeric_GaussLegendreRule` **共用同一条生成路径**（f64 生成
 *       后收窄），**不是**第二份实现。
 * @see XmNumeric_GaussLegendreRule
 */
XmStatus XmNumeric_GaussLegendreRuleF(int32_t n, float* x, float* w, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMERIC_QUADRATURE_H */
