/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Interpolation.h
 *  模块:   numeric（L6 数值方法） / interp（插值）
 *  职责:   一维插值：PCHIP 保形三次 Hermite、Chebyshev 谱逼近、自然三次样条、
 *          B 样条（精确插值）；对象生命周期、求值与求导（导数与函数值的误差
 *          语义分开）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 三形态的「导数一致性强度」必须逐个写明，否则调用方会误以为三者
 *      等价**（10 篇 §4.4 的明确要求）：PCHIP 的导数是**构造出来的**，与原函数
 *      导数无一致性保证（只在节点处与节点斜率一致，单调区间上保号）；Chebyshev
 *      的导数由**逼近多项式解析求导**，对解析函数以谱精度一致；自然三次样条的
 *      导数与插值函数逐点自洽，与原函数导数的接近程度取决于数据光滑性。
 *
 *      **R2 一律禁止外插**：超出节点范围即 `XM_DOMAIN`。外插的多项式在端点外
 *      必然振荡，属于「静默给出错值」（10 篇 §4.4）——这是本层明确不承诺的。
 *
 *      **R3 插值逼近误差是估计不是上界**：插值误差依赖数据光滑性，调用方给不
 *      出 ⇒ `err` 只承载**可算的 E1 舍入部分**，逼近误差走独立字段
 *      `errEstimateAbs`（与求积族同款，10 篇 §4.9）。⚠ **Chebyshev 形态的 `err`
 *      另含「谱微分算子的条件数因子 `nodes²`」**（10 篇 §4.9 的 📌 注）⇒ 它仍是
 *      **舍入**部分（不是逼近误差）⇒ 逼近误差仍归 `errEstimateAbs`（口径不变）。
 *
 *      **R4 B 样条形态（`XM_INTERP_BSPLINE`）是「精确插值」的局部支撑形态**：
 *       节点向量由**库**从 x 构造（两端夹持、内部节点取数据点）⇒ 样条在数据点
 *       上**精确插值**（不是拟合、不是平滑）；基函数是 Cox–de Boor 的 B 样条基
 *       ⇒ 天然满足**分区单位性**（Σ N_j ≡ 1）且求值是 O(p)（局部支撑）。
 *       它与三次样条 / PCHIP 的区别在**导数一致性强度**：B 样条的导数由 B 样条
 *       系数递推得 ⇒ 与插值函数**逐点自洽**，与原函数导数的接近程度**取决于数据
 *       光滑性**（同 PCHIP / 三次样条的诚实口径，10 篇 §4.4）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision、core/status、numeric/chebyshev（取三个上界宏）
 *  导出:   XmInterpKind、XmInterp、XmInterpResult、XmInterp_Create、
 *          XmInterp_Destroy、XmInterp_Eval、XmInterp_Deriv、
 *          XM_INTERP_BSPLINE_DEGREE、XM_INTERP_BSPLINE_MAX_POINTS
 *  不变量: 插值对象创建成功后自带节点与数据的**自有副本**（不引用调用方缓冲）；
 *          成功时 result->err.abs 恒为有限非负值；失败时 result 不被改写
 *  线程:   reentrant（对象创建后只读 ⇒ 多线程可并发求值）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O602：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：文档化 `n` 的上限
 *                             （PCHIP / 三次样条 ≤ 1 048 576；Chebyshev ≤ 1 024）
 *                             ——越界在分配之前判红 ⇒ 分配失败被限制在有界的
 *                             小额申请上（25 篇 §3）
 *      2026-10-23  rev3  W18（负责人裁定二 / 三）：规范性说明中的裸数字改写为
 *                             公共宏名（XM_NUMERIC_MAX_WORK_ELEMS / _NODES，定义在
 *                             numeric/chebyshev）；并按裁定二订正 rev2 条目「分配失败
 *                             不可达」的措辞（① **不承诺**字面返回 `XM_OOM`）
 *      2026-10-23  rev4  W28（公共承诺无背书）：`XmInterp_Create` 的 `@retval` 由
 *                             `XM_UNSUPPORTED` 订正为 `XM_NOT_IMPLEMENTED` —— 公共头
 *                             承诺的码与实现不一致（实现自 rev1 起即返回
 *                             `XM_NOT_IMPLEMENTED`，且有在册断言钉住）⇒ 按 03 篇的
 *                             错误码语义订正：**未接线 ≠ 能力边界**（FMM 是"逻辑尚未
 *                             接线"的形态，不是"能力边界"）⇒ **只改注释 ⇒ ABI 零漂移**；
 *                             **实现不动**，既往在册断言不受影响
 *      2026-10-23  rev5  R7-WB（L6 补齐 B 样条形态）：`XmInterpKind` 新增
 *                             `XM_INTERP_BSPLINE = 4`（**枚举即 ABI** ⇒ ABI 快照
 *                             需由负责人统一重生成）；新增两个公共宏
 *                             `XM_INTERP_BSPLINE_DEGREE`（= 3，形态的固定次数）
 *                             与 `XM_INTERP_BSPLINE_MAX_POINTS`
 *                             （= XM_NUMERIC_MAX_WORK_ELEMS / 7，配置方程组的
 *                             带状工作区 ≤ 8 MiB ⇒ D-45 ①「有界分配」）。
 *                             **结构体布局零变更**（`XmInterp` 的字段与 sizeof
 *                             不变 ⇒ 句柄 ABI 不漂移）
 *      2026-10-23  rev6  R7-WB：`XmInterp_Create` 的 `@retval` 补齐**公共面此前
 *                             未登记**的两个返回码：① `XM_NUMERIC`（系数构造失败
 *                             ——实现自 rev1 起即返回，此前只在实现里、没进契约）；
 *                             ② B 样条形态的**点数下界**（n ≥ p+1）归入
 *                             `XM_BAD_PARAM`（参数类问题，不落到 XM_NUMERIC）。
 *                             同时订正 `errEstimateAbs` 的口径说明：**值路径**
 *                             （h²/8·|f''|）与**导数路径**（h·|f''|/2）不同。
 *                             **只改注释 ⇒ ABI 零漂移**
 *      2026-10-24  rev7  W-N1b（FMM 裁定落盘 + 导数阶数契约订正）：①
 *                             `XM_INTERP_FMM` 的枚举注释改为「**预留位：本版不实现**」
 *                             （10 篇 §4.4 的负责人裁定；28 篇 D-77）⇒ **枚举值
 *                             `= 2` 不变 ⇒ ABI 零漂移**；② `XmInterp_Deriv` 的
 *                             `order` **取值域**按形态写明：**只有
 *                             `XM_INTERP_CHEBYSHEV` 支持三阶导**（PCHIP / 自然三次
 *                             样条 / B 样条是分段三次形态 ⇒ 三阶导是跳变函数 ⇒
 *                             `order == 3` 返回 `XM_UNSUPPORTED`）。
 *                             ⚠ **此前头承诺 `0 ≤ order ≤ 3` 对全部形态**，而实现
 *                             对非 Chebyshev 形态的 `order == 3` 返回
 *                             `XM_UNSUPPORTED` ⇒ **头承诺比实现宽**；且实现侧
 *                             **Chebyshev 的 `order == 3` 原先返回的是函数值**
 *                             （静默给出错值）⇒ 公共头与实现**同步**订正。
 *                             **只改注释 ⇒ ABI 零漂移**
 *      2026-10-24  rev8  W-L6c（Chebyshev 路径的 `err.abs` 恢复为**真上界**）：
 *                             ★ **行为变更（界的数值会变）**：Chebyshev 形态的
 *                             `err.abs` 原先**未乘**谱微分算子的条件数因子 ⇒ n ≳ 16
 *                             起**低于**真实误差（实测最大偏离 3.7e+04 倍）⇒ 违反
 *                             03 篇 §3.1（上界语义）⇒ 实现已按 **10 篇 §4.9 的
 *                             📌 注**乘上 `nodes²`（**正本早已写明要求 ⇒ 实现欠账，
 *                             不是契约变更**）。
 *                             ⇒ **公共头的 `@note` 同步写明** ① `err.abs` 含条件数
 *                             因子 `nodes²`（**仅 Chebyshev 形态**）② `err.abs` 的
 *                             **覆盖范围**（只含舍入部分，**不含逼近误差** ⇒ 逼近误差
 *                             仍走 `errEstimateAbs`，口径未动）⇒ 头与实现不分叉。
 *                             **只改注释 ⇒ ABI 零漂移**
 *============================================================================*/
#ifndef XMATH_NUMERIC_INTERPOLATION_H
#define XMATH_NUMERIC_INTERPOLATION_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Chebyshev.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 插值形态（枚举即 ABI；值一经发布不改）
typedef enum XmInterpKind {
    XM_INTERP_PCHIP     = 0, ///< 保形三次 Hermite（Fritsch–Carlson 限幅）
    XM_INTERP_CHEBYSHEV = 1, ///< Chebyshev 谱逼近（可求导，谱精度）
    XM_INTERP_FMM       = 2, ///< **预留位：本版不实现**（见 10 篇 §4.4 的负责人裁定段）；**枚举值不变**
    XM_INTERP_CUBIC     = 3, ///< 自然三次样条（经典参照基线）
    XM_INTERP_BSPLINE   = 4  ///< B 样条（Cox–de Boor 基；**精确插值**；可求一/二阶导）
} XmInterpKind;

/**
 * @brief B 样条形态的**次数**。[STABLE]
 * @note 公共面没有「次数」入参（`XmInterp` 只有 x / y）⇒ B 样条的次数由**本宏**
 *       固定，调用方可直接引用同一份数字而不必抄字面量。
 * @note 三次是本层的取舍：三次 B 样条与三次 Hermite / 三次样条同阶 ⇒ 三种形态的
 *       逼近误差可直接对比；更高次需要额外的配置方程组带宽与端部条件讨论。
 * @see XM_INTERP_BSPLINE_MAX_POINTS
 */
#define XM_INTERP_BSPLINE_DEGREE 3

/**
 * @brief B 样条形态的**数据点数上限**。[STABLE]
 * @note B 样条形态另有一档比其它形态更严的上界：构造期要解**配置方程组**
 *       `Σ_j N_j(x_i)·c_j = y_i`，其**带状**工作区是 `(2p+1)·n` 个 double ⇒
 *       `n ≤ XM_NUMERIC_MAX_WORK_ELEMS / 7` ⇒ 该工作区 ≤ 8 MiB ⇒ 分配失败被
 *       限制在**有界的小额申请**上（25 篇 §3；28 篇 D-45 ①「有界分配」；
 *       ⚠ 裁定二：① **不承诺**字面返回 `XM_OOM`）。
 * @note 其它形态（PCHIP / 三次样条 / Chebyshev）的上限是 `XM_NUMERIC_MAX_WORK_ELEMS`
 *       （其工作区是 O(n) 或 O(n²) 的另一种分布）。
 * @see XM_INTERP_BSPLINE_DEGREE, XM_NUMERIC_MAX_WORK_ELEMS
 */
#define XM_INTERP_BSPLINE_MAX_POINTS (XM_NUMERIC_MAX_WORK_ELEMS / 7)

/**
 * @brief 插值对象（版本化结构；调用方必须填 `structSize`）。[STABLE]
 * @note `x` / `y` 在 `XmInterp_Create` 之前由调用方提供；**创建成功后对象持有
 *       自有副本**，调用方可立即释放原缓冲。`coeffs` / `coeffsCap` 由库管理，
 *       调用方**不得**写入。
 */
typedef struct XmInterp {
    uint32_t    structSize;  ///< 调用方必须填 sizeof(XmInterp)
    uint8_t     kind;        ///< XmInterpKind；取值须落在枚举内
    int64_t     n;           ///< 数据点数；> 0（节点须严格递增）；**上限 XM_NUMERIC_MAX_WORK_ELEMS**
                             ///< （Chebyshev 形态另有一档更严的 **XM_NUMERIC_MAX_NODES**；
                             ///< **B 样条形态**另有一档 **XM_INTERP_BSPLINE_MAX_POINTS**；超出 ⇒ XM_BAD_PARAM）
    const double* x;         ///< 自变量节点（升序、严格递增）；长度 n
    const double* y;         ///< 因变量值；长度 n
    double*     coeffs;      ///< 内部系数缓冲（**库管理**，调用方不可写）
    int64_t     coeffsCap;   ///< coeffs 容量（元素个数）
    uint8_t     reserved[7]; ///< 保留；调用方必须置 0
} XmInterp;

/**
 * @brief 插值求值 / 求导结果（版本化结构）。[STABLE]
 */
typedef struct XmInterpResult {
    uint32_t   structSize;     ///< 调用方必须填 sizeof(XmInterpResult)
    double     value;          ///< 求值 / 导数值；失败时不写
    XmErrBound err;            ///< 误差**上界**：E1 舍入部分（**Chebyshev 形态另含谱微分算子的
                               ///< 条件数因子 `nodes²`**）；**不含逼近误差**；失败时不写
    double     errEstimateAbs; ///< 逼近误差**估计**（**非上界**，D-29：不得为 0）；失败时不写
    XmCert     cert;           ///< 恒为 XM_CERT_UNVERIFIED（逼近误差不可认证）
    uint8_t    reserved[4];    ///< 保留；调用方必须置 0
} XmInterpResult;

/**
 * @brief 构造插值对象。[STABLE]
 * @param[in]  spec 插值规格（kind / n / x / y；structSize 必须匹配）。
 * @param[out] out  新建的对象（失败时不写；**必须**经 XmInterp_Destroy 释放）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM spec / out 为空；structSize 不匹配；n <= 0；x / y 为空；
 *                节点非严格递增；数据含 NaN；**n > XM_NUMERIC_MAX_WORK_ELEMS**；或
 *                **形态为 XM_INTERP_CHEBYSHEV 且 n > XM_NUMERIC_MAX_NODES**；或
 *                **形态为 XM_INTERP_BSPLINE 且 n > XM_INTERP_BSPLINE_MAX_POINTS**；
 *                或 **形态为 XM_INTERP_BSPLINE 且 n < XM_INTERP_BSPLINE_DEGREE + 1**
 *                （三次 B 样条的配置方程组是 n×n ⇒ 点数不够即秩不足，属**参数类**问题）。
 * @retval XM_NOT_IMPLEMENTED 请求的形态本版未实现（XM_INTERP_FMM）。
 * @retval XM_OOM 系数缓冲分配失败。
 * @retval XM_NUMERIC 系数构造失败（配置方程组奇异或插值残差超阈）——**不给出错值**。
 * @note 对象持有节点与数据的**自有副本** ⇒ 调用方可在返回后释放原缓冲。
 * @note 系数缓冲走 `XmMem`（01 篇 §5：禁裸 new/delete）。
 * @note **B 样条形态（`XM_INTERP_BSPLINE`）的语义**：节点向量由**库**从 x 构造
 *       （两端 `XM_INTERP_BSPLINE_DEGREE + 1` 个重复节点 = 夹持；内部节点取数据点
 *       本身）⇒ 样条**在数据点上精确插值**（不是拟合）；求解用的配置方程组
 *       `Σ_j N_j(x_i)·c_j = y_i` 奇异或残差超阈时返回 `XM_NUMERIC`（**不给出错值**）。
 * @note **点数上限是「分配失败必须被处理」的落点**：三块自有副本的分配量随
 *       `n` 线性增长 ⇒ 上界让分配量有**可证上界** ⇒ 超出上界在**分配之前**
 *       就被判红（`XM_BAD_PARAM`）⇒ 分配失败被限制在**有界的小额申请**上
 *       （25 篇 §3；28 篇 D-45 ①「有界分配」；⚠ 裁定二：① **不承诺**字面返回
 *       `XM_OOM`）。**Chebyshev 形态另有一档更严的上界（XM_NUMERIC_MAX_NODES）**：
 *       它的拟合走三块 **O(n²)** 的正交化工作区 ⇒ 内存占用是二次的；
 *       **B 样条形态的上界是 XM_INTERP_BSPLINE_MAX_POINTS**：它的配置方程组走
 *       `(2p+1)·n` 的**带状**工作区。
 * @see XmInterp_Destroy, XmInterp_Eval, XmInterp_Deriv
 */
XmStatus XmInterp_Create(const XmInterp* spec, XmInterp** out);

/**
 * @brief 释放插值对象。[STABLE]
 * @param[in,out] interp 目标对象；NULL 时无操作。
 * @note 释放对象与其系数缓冲（走 `XmMem`，与分配同源）。
 */
void XmInterp_Destroy(XmInterp* interp);

/**
 * @brief 插值求值。[STABLE]
 * @param[in]  interp 插值对象；不可为 NULL。
 * @param[in]  x      求值点；须落在节点范围内（**禁止外插**）。
 * @param[out] result 结果；失败时**不写任何字段**。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM interp / result 为空，或 result->structSize 不匹配。
 * @retval XM_DOMAIN    x 超出节点范围（外插被拒，见盒式头 R2）。
 * @retval XM_NUMERIC   求值过程中出现 NaN / ±Inf。
 * @note `err` 只含**求值运算的 E1 舍入上界**；**逼近误差**（数据光滑性不足
 *       带来的偏差）在 `errEstimateAbs` 里，是**估计**不是上界。
 * @note ⚠ **`err.abs` 的覆盖范围（逐形态写明；10 篇 §4.9 纪律 2「`err` 的覆盖范围
 *       必须在每个公共头的 `@note` 里写明」）**：
 *       - **`XM_INTERP_CHEBYSHEV`**：`err.abs` = **E1 舍入上界 × 谱微分算子的条件数
 *         因子 `nodes²`**（`nodes` = 节点数）⇒ 覆盖「拟合系数合成 + Clenshaw 求值」
 *         整条链路的舍入放大（导数系数由 `2j·a_j` 组合而来 ⇒ 系数里的舍入被放大
 *         ~O(nodes²) 倍；**不乘**这个因子则 `err.abs` 会**低于**真实误差 ⇒ 违反
 *         03 篇 §3.1 的上界语义）。
 *       - **`XM_INTERP_PCHIP` / `XM_INTERP_CUBIC` / `XM_INTERP_BSPLINE`**：`err.abs`
 *         = **只含 E1 舍入上界**（分段多项式形态不涉及谱微分算子 ⇒ **无**此因子）。
 *       - **三种分段形态与 Chebyshev 形态都**：**不含逼近误差**（逼近误差走
 *         `errEstimateAbs`，是**估计**不是上界；03 篇 §3.4：上界与估计必须分字段）。
 * @see XmInterp_Deriv, XmInterp_Create
 */
XmStatus XmInterp_Eval(const XmInterp* interp, double x, XmInterpResult* result);

/**
 * @brief 插值求导。[STABLE]
 * @param[in]  interp 插值对象；不可为 NULL。
 * @param[in]  x      求值点；须落在节点范围内（**禁止外插**）。
 * @param[in]  order  导数阶数（**逐形态**：PCHIP / 自然三次样条 / B 样条 = 0…2；
 *                       `XM_INTERP_CHEBYSHEV` = 0…3；order > 3 ⇒ XM_UNSUPPORTED）。
 * @param[out] result 结果；失败时**不写任何字段**。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM interp / result 为空，或 result->structSize 不匹配。
 * @retval XM_DOMAIN    x 超出节点范围（外插被拒）。
 * @retval XM_UNSUPPORTED order > 3；或 **order == 3 且形态不是 `XM_INTERP_CHEBYSHEV`**。
 * @retval XM_NUMERIC   求值过程中出现 NaN / ±Inf。
 * @note **逐形态的导数阶数上限**（10 篇 §4.4：「各形态的导数一致性强度不同，必须在
 *       头注释分别写明」）：**只有 `XM_INTERP_CHEBYSHEV` 支持三阶导** —— 它的导数由
 *       **逼近多项式解析求导** ⇒ 高阶导仍有意义；PCHIP / 自然三次样条 / B 样条都是
 *       **分段三次**形态 ⇒ 二阶导已是最多连续的一阶导，**三阶导是分段常量的跳变
 *       函数**（在节点处不连续）⇒ 本层**不承诺**其三阶导 ⇒ 这三种形态的
 *       `order == 3` 返回 `XM_UNSUPPORTED`（**不返回错值**）。
 * @note **导数的误差语义与函数值不同**（10 篇 §2.2）：高阶导的 E1 放大更显著
 *       （每次求导把相对误差放大约一个阶），故 `err` 的口径按阶数分别给出。
 * @note ⚠ **`err.abs` 的覆盖范围（逐形态写明；10 篇 §4.9 纪律 2）**：
 *       - **`XM_INTERP_CHEBYSHEV`**：`err.abs` = **E1 舍入上界（随阶数放大）× 谱微分
 *         算子的条件数因子 `nodes²`**（`nodes` = 节点数）⇒ 覆盖「拟合系数合成 →
 *         导数系数组合（`2j·a_j`）→ Clenshaw 求值」整条链路的舍入放大；**不乘**这个
 *         因子则 `err.abs` 会**低于**真实误差 ⇒ 违反 03 篇 §3.1 的上界语义。
 *         （`order == 3` 另按「拟合系数舍入 + 三阶导系数的绝对值和 + 条件数因子」
 *         的口径给出。）
 *       - **`XM_INTERP_PCHIP` / `XM_INTERP_CUBIC` / `XM_INTERP_BSPLINE`**：`err.abs`
 *         = **只含 E1 舍入上界**（分段多项式形态不涉及谱微分算子 ⇒ **无**此因子）。
 *       - **全部形态都**：**不含逼近误差**（逼近误差走 `errEstimateAbs`）。
 * @note **逼近误差的「估计」走 `errEstimateAbs`（D-29：不得为 0）**：导数逼近
 *       原函数的误差**既不进 `err.abs`**（它不是可证的舍入上界），**也不允许被
 *       报成 0**（0 会被读成「这里没有误差」——与 A-036 的 `Xm_UlpSize` 同类缺陷）。
 *       取值口径：Chebyshev 形态给**求导后的谱尾指示** `|c_{n−1}|·(n−1)·链式因子^order`；
 *       PCHIP / 三次样条 / **B 样条**给**曲率代理**（`h` = 局部小区间宽度）：
 *       **值路径**给 `h²/8·|f''|`（插值误差的标准曲率代理），**导数路径**给
 *       `h·|f''|/2`（保守代理，对二阶导亦成立）——两条路径的口径不同，**不可混用**。
 * @note ⚠ `errEstimateAbs` 是**估计不是上界**（数据不光滑时可能低估）⇒ 调用方
 *       **不得**拿它当误差界用；可证的上界只有 `err.abs`（03 篇 §3.4：上界与估计
 *       必须分字段）。
 * @note PCHIP 是 **C¹ 而非 C²** ⇒ 二阶导在节点处可能不连续（本接口给的是
 *       **区间内**的导数，节点处取右极限）。
 * @see XmInterp_Eval
 */
XmStatus XmInterp_Deriv(const XmInterp* interp, double x, int32_t order, XmInterpResult* result);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_NUMERIC_INTERPOLATION_H */
