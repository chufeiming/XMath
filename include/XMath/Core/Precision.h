/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Precision.h
 *  模块:   core（L0 底座） / prec（精度策略与可验证契约）
 *  职责:   精度一等公民的契约面：精度档位、误差界、可判定性、异常值策略、模板化
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本头是 03 篇《数值契约与精度策略》的 C++ 落地，不是另一套发明**：03 篇
 *      §3 开头已定"凡涉及精度与误差的语义**一律以本篇为准**，不得各自发明"。本
 *      头只做三件事：把 03 篇的语义**声明成可编译的冻结契约**、给出**跨编译器
 *      一致**的判定实现、给出**后续各层直接引用**的使用范式。
 *
 *      **R11 误差界是"绝对 + 相对"双分量（03 篇 §3.1）**：本库承诺的精度是形如
 *      `|真值 - 近似| <= abs` **或** `|真值 - 近似| <= rel * |值|` 的**上界**
 *      （worst-case bound，非估计值）——**两个字段各自是一个独立的上界声明**；
 *      调用方判定"误差是否落在界内"时按 **D-22**（03 篇 §3.1）**取宽松者**：
 *      **有效上界 = max(abs, rel * |值|)**，二者**任一满足即可**。
 *      ⚠ **2026-10-24 订正（V-3 复核：原式与 D-22 组合语义冲突）**：原写
 *      `|真值 - 近似| <= abs + rel * |真值|`（**加法式**）—— 加法式比 D-22 的
 *      max 式**更严**，把它写成"本库承诺的精度"会与 03 篇 §3.1 的组合语义相悖；
 *      且 03 篇 §3.1 **明文要求**「把『有效上界』的定义写进 `Precision.h` 的字段
 *      注释」⇒ ⇒ **改为 D-22 口径**（同款加法式表述另见
 *      `include/XMath/Special/Bessel.h` 与 `src/Symbolic/Eval/Evaluate.cpp`，
 *      **已同批订正**）。两分量与区间/球算术天然同形——L11 可验证层可直接把
 *      XmErrBound 转成区间半径，不必再做一次语义翻译。`abs`/`rel` 皆 0 **只**表示
 *      "精确"；用 0 冒充"算得很准"是**禁止**的（03 篇 §3.1）。
 *
 *      **R12 可判定性四态（03 篇 §4）是本库与 GSL、Boost.Math 的关键差别**：后两
 *      者的做法是"返回 bool 表示是否成功"，失败时调用方只知道"没成"，既不知道结
 *      果有多准、也不知道能不能信。本库把"这个结论能不能被判定"提升为**返回值
 *      的一部分**：BOUNDED 意味着误差界有效，UNVERIFIED 意味着"普通浮点路径的
 *      默认态"（无可认证依据），INCONCLUSIVE 意味着"**不知道**"——§4.1 的核心
 *      论据是"不知道"与"恰好在边界上"**必须能区分**，否则调用方只能靠加容差糊
 *      过去，而加容差恰恰是鲁棒性问题的根源。
 *
 *      **R13 异常值判据一律基于位型，不用比较（03 篇 §5.2）**：03 篇明文"禁把
 *      `x != x` 当作 NaN 检测的公开写法"——`-ffast-math` 会把它优化成常量 false。
 *      故本头的 NaN/Inf/有限判定全部走 IEEE-754 位型，在 GCC/Clang/MSVC 下逐位
 *      一致，且不受优化选项影响。
 *
 *      **R14 NaN 入参判坏参数、运算产生的 NaN 判数值失效，二者不得混同（03 篇
 *      §5.1）**：NaN 不携带任何信息（"未知"不是"取值"），把它当坏参数能让调用方
 *      立刻定位到"**我的数据脏了**"；若也判成数值失效，调用方无法区分"我的输入
 *      脏"与"你的算法不稳"。但 **±Inf 入参不得一律拒绝**（03 篇 §5.1："直接判
 *      BAD_PARAM 会误杀合法的极限用法"，如 `exp(+inf)=inf`）——它是否合法**依函
 *      数定义域而定**，故本头提供两级守卫：通用守卫只拦 NaN，域排除 Inf 的函数
 *      才用严格守卫。
 *
 *      **R15 三档精度各有显式 ABI 入口、公共 ABI 不暴露模板（03 篇 §2.1/§2.2/
 *      §8.6）**：模板实例化不跨 DSO 边界稳定，且会随**调用方**的编译选项生成不同
 *      代码 ⇒ 摧毁"跨平台位级可复现"这条核心承诺。故算法模板只存在于实现层，
 *      公共 ABI 暴露 f32（`F` 前缀）/ f64（无后缀）/ f80-f128（`L` 后缀）三套
 *      **显式**函数，且三套**必须由同一份模板骨架产生**（不允许"高精度版本另写
 *      一套"）。L 档结果**随平台变化**（x86-64 为 80 位扩展、AArch64 常等于
 *      f64）⇒ 凡用 L 档的 API，头注释必须标注。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（仅标准整型与标准库 <bit>/<cfloat>/<cmath>/<limits>）
 *  导出:   XmReal、XmReal32、XmRealL、XmErrBound、XmCert、XmFpPolicy、
 *          XM_FP_FAST、XM_CERT_ALLOW_BOUNDED、XmRealTraits、Xm_IsNaN、Xm_IsInf、
 *          Xm_IsFinite、Xm_Signbit、Xm_UlpSize、Xm_UlpHalf、Xm_CheckNaNInput、
 *          Xm_CheckFiniteInput、Xm_CheckResult、XmErrBound_Abs、XmErrBound_Rel、
 *          XmErrBound_Merge、XmCert_Allowed
 *  不变量: Xm_IsNaN(x) 为真 ⇒ Xm_IsFinite(x) 为假；Xm_IsInf(x) 为真 ⇒ 非 NaN；
 *          XM_FP_FAST=1 ⇒ XM_CERT_ALLOW_BOUNDED==0；XmErrBound 构造出的界
 *          分量皆非负；**Xm_UlpSize(x) 对任意有限 x 恒 > 0**（次正规区取 2^-1074）
 *  线程:   immutable（全部为纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *      2026-10-20  rev2  对齐 03 篇《数值契约与精度策略》：XmCert 扩为四态
 *                        （UNVERIFIED / INCONCLUSIVE）、NaN/Inf 判定改位型、
 *                        补 XmRealL 档、±Inf 入参改依定义域分判、误差界
 *                        补"误差界未知 = +inf"语义
 *      2026-10-21  rev3  修 `Xm_UlpSize` 在**次正规区**返回 0 的缺陷：原实现用
 *                        `ldexp(1.0, e-53)`，而次正规数的指数极小 ⇒ 该表达式
 *                        **下溢成 0** ⇒ 调用方按 `0.5*ULP` 算误差界得到
 *                        **界 = 0**（谎称精确，违反 03 篇 §3.1「`XmErrBound`
 *                        是上界」）⇒ 现按本头文档契约返回 2^-1074（次正规区等距）。
 *============================================================================*/
#ifndef XMATH_CORE_PRECISION_H
#define XMATH_CORE_PRECISION_H

#include "XMath/Core/Status.h"

#include <bit>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <limits>

#ifdef __cplusplus
extern "C" {
#endif

/// 默认实数档（f64）：全库数值 API 的标量类型 [STABLE]
typedef double XmReal;

/// f32 实数档（float；批量/实时场景） [STABLE]
typedef float XmReal32;

/// f80/f128 实数档（long double；**精度随平台变化**，见盒式头 R15） [STABLE]
typedef long double XmRealL;

/// 误差界：`abs` 是 `|真值 - 近似| <= abs` 的上界、`rel` 是
/// `|真值 - 近似| <= rel * |值|` 的上界（03 篇 §3.1）——**两者各自独立成立**；
/// 调用方判定"是否落在界内"按 **D-22** 取宽松者：有效上界 = max(abs, rel * |值|)
/// ⚠ 2026-10-24 订正（V-3 复核）：原写 `|真值 - 近似| <= abs + rel * |真值|`
/// （加法式）⇒ 与 D-22 的 max 组合语义冲突 ⇒ 已改为逐字段语义 + D-22 判定口径
/// 语义：abs/rel 均为**上界**（worst-case bound，非估计值）；实现不得给出无依据的界
/// @note 两者皆 0 **只**表示"精确"（XmCert 为 XM_CERT_EXACT）；用 0 冒充"算得
///       很准"是禁止的（03 篇 §3.1）
/// @note abs 或 rel 为 +inf 表示"**误差界未知**"（实现自认无法给出上界），
///       禁止与"精确"混淆（03 篇 §3.3）
typedef struct XmErrBound {
    double abs;  ///< 绝对误差上界（覆盖真值接近 0 的情形）
    double rel;  ///< 相对误差上界（覆盖真值量级大的情形）
} XmErrBound;

/// 可判定性状态（03 篇 §4；本库相对 GSL/Boost.Math 的关键差别）
typedef enum XmCert {
    XM_CERT_EXACT        = 0,  ///< 结果可证明精确（如整数上的恒等式）
    XM_CERT_BOUNDED      = 1,  ///< 有有效误差界，但结论未必可判定（如区间不跨零）
    XM_CERT_UNVERIFIED   = 2,  ///< 无可认证依据（普通浮点路径的默认态）
    XM_CERT_INCONCLUSIVE = 3   ///< 判定失败：区间跨零 / 收敛证据不足（"不知道"）
} XmCert;

/// 浮点环境策略（与编译期 XM_FP_FAST 对应，供运行时自述） [STABLE]
typedef enum XmFpPolicy {
    XM_FP_POLICY_STRICT = 0,  ///< 严格模式：关闭 FMA 收缩与快速数学，位级可复现
    XM_FP_POLICY_FAST   = 1   ///< 快速模式：允许 FMA 收缩，**放弃**位级可复现
} XmFpPolicy;

/// 编译期浮点开关：1 = 允许 FMA 收缩（快速模式）；0 = 严格模式
/// 由构建系统下发（xmath_core 的 PUBLIC 编译定义，见 cmake/layers/L0_Core.cmake）；
/// 未定义时按 0（严格）处理——**宁可宣称更严，也不虚报能力**
#ifndef XM_FP_FAST
#define XM_FP_FAST 0
#endif

/// 编译期是否允许声明"有界但未必可判定"（XM_CERT_BOUNDED）认证
/// XM_FP_FAST=1 时 FMA 收缩被打开 ⇒ 解析误差界所依赖的"每个四则运算只舍入一次"
/// 前提失效 ⇒ 不得再声明 BOUNDED。
/// ⚠ 此条是对 03 篇 §7"禁 FMA 收缩"的**收紧**（03 篇未直接规定），不与其冲突：
///   快速构型下解析误差界的推导前提确实不成立，故只能给 EXACT/UNVERIFIED。
#define XM_CERT_ALLOW_BOUNDED ((XM_FP_FAST) ? 0 : 1)

/// 默认实数档的机器精度（2^-52） [STABLE]
#define XM_REAL_EPSILON DBL_EPSILON

/// f32 实数档的机器精度（2^-23） [STABLE]
#define XM_REAL32_EPSILON FLT_EPSILON

/// 默认实数档的最大有限值 [STABLE]
#define XM_REAL_MAX DBL_MAX

/// f32 实数档的最大有限值 [STABLE]
#define XM_REAL32_MAX FLT_MAX

#ifdef __cplusplus
} /* extern "C" */
#endif

/* ───────────────────────────────────────────────────────────────────────────
 * 浮点环境谓词（位型判定，不用比较、不用 std::isnan —— 03 篇 §5.2）
 *
 * 为什么：03 篇明文"禁直接使用 std::isnan / std::isinf"与"禁把 `x != x` 当作
 *       NaN 检测的公开写法"（-ffast-math 会把它优化掉）。IEEE-754 的位型是
 *       标准规定的事实，在 GCC/Clang/MSVC 下逐位一致，且与优化选项无关。
 * ──────────────────────────────────────────────────────────────────────── */

/// 判定是否为 NaN（IEEE-754：指数全 1 且尾数非 0）
/// @note NaN 入参按 03 篇 §5.1 判 XM_BAD_PARAM；运算中产生的 NaN 判 XM_NUMERIC
inline bool Xm_IsNaN(XmReal x)
{
    const uint64_t u = std::bit_cast<uint64_t>(x);
    return ((u & 0x7FF0000000000000ULL) == 0x7FF0000000000000ULL) &&
           ((u & 0x000FFFFFFFFFFFFFULL) != 0ULL);
}

/// 判定是否为 ±Inf（IEEE-754：指数全 1 且尾数为 0）
inline bool Xm_IsInf(XmReal x)
{
    const uint64_t u = std::bit_cast<uint64_t>(x);
    return (u & 0x7FFFFFFFFFFFFFFFULL) == 0x7FF0000000000000ULL;
}

/// 判定是否为有限值（IEEE-754：指数不是全 1）
inline bool Xm_IsFinite(XmReal x)
{
    const uint64_t u = std::bit_cast<uint64_t>(x);
    return (u & 0x7FF0000000000000ULL) != 0x7FF0000000000000ULL;
}

/// 取符号位（-0.0 返回 true；NaN 的符号位按 IEEE 规定保留）
inline bool Xm_Signbit(XmReal x)
{
    return (std::bit_cast<uint64_t>(x) >> 63) != 0ULL;
}

/// 该量级处的 ULP（末位单位）大小：相邻可表示实数之差
/// @note 子正规数区间返回 2^-1074（最小正增量）；x==0 时返回最小正增量
/// @warning **次正规区必须单独处理**（2026-10-21 修）：此前本函数用
///   `ldexp(1.0, e-53)` 计算，而次正规数的 `frexp` 指数极小 ⇒ 该表达式**下溢成 0**
///   ⇒ 调用方按 `0.5 * Xm_UlpSize(x)` 算误差界时得到**界 = 0** ⇒ 界**谎称"精确"**，
///   而该处的实际舍入误差不为 0（违反 03 篇 §3.1「`XmErrBound` 是上界」）。
///   ⇒ 现在的口径：**全部次正规数的相邻间距恒为 2^-1074**（次正规区是等距的），
///   故 `|x| < 最小正规数` 时直接返回 `denorm_min()`，与本函数的文档契约一致。
inline XmReal Xm_UlpSize(XmReal x)
{
    if (x == 0.0) {
        return std::numeric_limits<XmReal>::denorm_min();
    }
    /* `min()` 在此**不是哨兵**（AGENTS.md 禁的是拿它当"无值"标记），
     * 而是"最小正规数"这个真实常量，用来划分次正规区。 */
    const XmReal ax = (x < 0.0) ? -x : x;
    if (ax < std::numeric_limits<XmReal>::min()) {
        return std::numeric_limits<XmReal>::denorm_min();
    }
    int e = 0;
    std::frexp(x, &e);
    return std::ldexp(1.0, e - 53);
}

/// 该量级处的**可表示**末位舍入项上界（正常量级 = 半 ULP）
/// @note **为什么需要它**：`0.5 * Xm_UlpSize(x)` 在**次正规区**会下溢成 **0**
///   （半 ULP = 2^-1075 **不是可表示的 double**）⇒ 拿它当误差界的舍入项会得到
///   **界 = 0**，即"这里没有舍入误差"——那是**谎话**（次正规区的相邻间距是
///   2^-1074，舍入误差确实不为 0）。
/// @note 契约：返回值是**可表示**的 double，且 **≥ 该量级处的真实舍入误差**；
///   正常量级取半 ULP；次正规区取**整 ULP**（2^-1074）——这是**可表示**的最小
///   非零上界。
/// @note 用法：算误差界时用 `Xm_UlpHalf(result)` 而不是 `0.5 * Xm_UlpSize(result)`。
inline XmReal Xm_UlpHalf(XmReal x)
{
    const XmReal u = Xm_UlpSize(x);
    const XmReal half = 0.5 * u;
    /* 半 ULP 不可表示（次正规区）⇒ 退回整 ULP，仍是可表示的上界 */
    if ((half == 0.0) && (u > 0.0)) {
        return u;
    }
    return half;
}

/// 通用入参守卫：**只拦 NaN**（03 篇 §5.1）
/// @param[in] x 待检实数
/// @return XmStatus 非 NaN 返回 XM_OK；NaN 返回 XM_BAD_PARAM
/// @note ±Inf **放行**：多数函数在 ±Inf 处有定义（`exp(+inf)=inf`），是否合法
///       **依函数定义域**而定（03 篇 §5.1）。定义域排除 ±Inf 的函数请改用
///       Xm_CheckFiniteInput。
inline XmStatus Xm_CheckNaNInput(XmReal x)
{
    return Xm_IsNaN(x) ? XM_BAD_PARAM : XM_OK;
}

/// 严格入参守卫：NaN 判坏参数、±Inf 判值域外
/// @param[in] x 待检实数
/// @return XmStatus 有限返回 XM_OK；NaN 返回 XM_BAD_PARAM；±Inf 返回 XM_DOMAIN
/// @note **仅用于定义域明确排除 ±Inf 的函数**；其余函数用 Xm_CheckNaNInput，
///       否则会误杀合法的极限用法（03 篇 §5.1）。
inline XmStatus Xm_CheckFiniteInput(XmReal x)
{
    if (Xm_IsNaN(x)) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsInf(x)) {
        return XM_DOMAIN;
    }
    return XM_OK;
}

/// 结果守卫：运算中途产生的非有限结果判数值失效（03 篇 §5.1）
/// @param[in] r 待检结果
/// @return XmStatus 有限返回 XM_OK；NaN 或 ±Inf 返回 XM_NUMERIC
/// @note **下溢到 0 是正常结果**，判 XM_OK（03 篇 §5.1）——0 是有限值。
inline XmStatus Xm_CheckResult(XmReal r)
{
    return Xm_IsFinite(r) ? XM_OK : XM_NUMERIC;
}

/// 构造纯绝对误差界
inline XmErrBound XmErrBound_Abs(double absTol)
{
    XmErrBound b;
    b.abs = absTol;
    b.rel = 0.0;
    return b;
}

/// 构造纯相对误差界
inline XmErrBound XmErrBound_Rel(double relTol)
{
    XmErrBound b;
    b.abs = 0.0;
    b.rel = relTol;
    return b;
}

/// 合并两个误差界（独立误差源的并合：两个分量分别相加）
/// @note 误差界是上界，合并时取"和"而非"最大值"——取最大值会低估复合误差
inline XmErrBound XmErrBound_Merge(XmErrBound a, XmErrBound b)
{
    XmErrBound out;
    out.abs = a.abs + b.abs;
    out.rel = a.rel + b.rel;
    return out;
}

/// 认证级别是否可声明（编译期封顶：快速模式不得声明 BOUNDED，见盒式头 R13）
inline bool XmCert_Allowed(XmCert c)
{
    if (c == XM_CERT_BOUNDED) {
        return XM_CERT_ALLOW_BOUNDED != 0;
    }
    return true;
}

/* ───────────────────────────────────────────────────────────────────────────
 * 精度模板化契约（03 篇 §2.2 / §8.6；盒式头 R15）
 *
 * 机制：XmRealTraits<T> 只承载**编译期常量**，用模板特化把"某一精度的机器参数"
 * 固定下来（机器精度、有效位数、最大值、类型名）。算法以模板实现并按 traits
 * 取参数，编译器据此生成三档独立代码——**无虚调用、无运行时分派**。
 *
 * 三档的 ABI 入口命名（03 篇 §2.1）：f32 用 `F` 前缀、f64 无后缀、
 * f80/f128 用 `L` 后缀。**三套入口必须由同一份模板骨架产生**——不允许"高精度
 * 版本另写一套"，否则两套实现会各自漂移（这是高精度难以真正落地的根因）。
 *
 * 为什么 traits 可以留在公共面而算法模板不行：
 *   · traits 的成员全是 static constexpr ⇒ 不产生任何符号 ⇒ 不进 ABI；
 *   · 算法模板一旦公开，其实例化点散布在调用方 TU 里，跨 DSO 不稳定，且会随
 *     调用方的 fast-math/FMA 选项生成不同代码 ⇒ 破坏位级可复现。
 *
 * ⚠ L 档（long double）**结果随平台变化**（x86-64 为 80 位扩展，AArch64 常等于
 *   f64）⇒ 禁止把 L 档结果当作跨平台可复现的；凡用 L 档的 API，头注释必须标注。
 * ──────────────────────────────────────────────────────────────────────── */

/// 实数类型特征（编译期分派载体；公共面只承载编译期常量，不产生 ABI 符号）
/// @note 公共面只特化 float/double/long double 三档；算法按 traits 取机器参数
template <class T>
struct XmRealTraits;

/// f32 档特征
template <>
struct XmRealTraits<float> {
    using Type = float;                            ///< 标量类型
    static constexpr int kDigits = FLT_MANT_DIG;   ///< 有效二进制位数（含隐含位）
    static constexpr float kEpsilon = FLT_EPSILON;  ///< 机器精度 2^-23
    static constexpr float kMax = FLT_MAX;          ///< 最大有限值
    static constexpr const char* kName = "float";   ///< 类型名（诊断用）
};

/// f64 档特征
template <>
struct XmRealTraits<double> {
    using Type = double;                             ///< 标量类型
    static constexpr int kDigits = DBL_MANT_DIG;     ///< 有效二进制位数（含隐含位）
    static constexpr double kEpsilon = DBL_EPSILON;  ///< 机器精度 2^-52
    static constexpr double kMax = DBL_MAX;           ///< 最大有限值
    static constexpr const char* kName = "double";    ///< 类型名（诊断用）
};

/// f80/f128 档特征（精度随平台变化）
/// @note 在 MSVC 与 AArch64 上 long double 常与 double 同精度 ⇒ kEpsilon 与
///       f64 档相同；该档**结果不可当作跨平台可复现的**（03 篇 §2.1）
template <>
struct XmRealTraits<long double> {
    using Type = long double;                             ///< 标量类型
    static constexpr int kDigits = LDBL_MANT_DIG;         ///< 有效二进制位数（含隐含位）
    static constexpr long double kEpsilon = LDBL_EPSILON; ///< 机器精度
    static constexpr long double kMax = LDBL_MAX;          ///< 最大有限值
    static constexpr const char* kName = "long double";    ///< 类型名（诊断用）
};

/* ───────────────────────────────────────────────────────────────────────────
 * 精度策略使用示例（后续各层直接引用本节，避免各自发明用法）
 * ──────────────────────────────────────────────────────────────────────── */

/**
 * @example 例 1 —— 通用入参守卫：NaN 判坏参数，±Inf 放行。
 * @code
 * XmStatus st = Xm_CheckNaNInput(x);   // NaN → XM_BAD_PARAM；±Inf → XM_OK
 * if (!XM_SUCCEEDED(st)) { return st; }
 * @endcode
 * 依据：03 篇 §5.1（±Inf 是否合法依函数定义域而定，不得一律 BAD_PARAM）。
 */

/**
 * @example 例 2 —— 定义域排除 ±Inf 的函数才用严格守卫。
 * @code
 * XmStatus st = Xm_CheckFiniteInput(x);  // NaN → XM_BAD_PARAM；±Inf → XM_DOMAIN
 * @endcode
 * 依据：03 篇 §5.1（超出定义域的按 XM_DOMAIN）。
 */

/**
 * @example 例 3 —— 结果守卫：运算产生的非有限值判数值失效。
 * @code
 * XmReal y = a / b;
 * if (!XM_SUCCEEDED(Xm_CheckResult(y))) { return XM_NUMERIC; }   // 中间 NaN/Inf 传播
 * @endcode
 * 依据：03 篇 §5.1（运算中产生 NaN → XM_NUMERIC；溢出 → XM_NUMERIC；下溢到 0 正常）。
 */

/**
 * @example 例 4 —— 精确结果宣称 EXACT，误差界给 0。
 * @code
 * XmErrBound eb = XmErrBound_Abs(0.0);   // 两者皆 0 = 精确
 * XmCert  cert = XM_CERT_EXACT;
 * @endcode
 * 依据：03 篇 §3.1（皆 0 只表示精确；不允许用 0 冒充"算得很准"）。
 */

/**
 * @example 例 5 —— 解析闭式结果宣称 BOUNDED 并给先验误差界。
 * @code
 * XmErrBound eb = XmErrBound_Merge(XmErrBound_Abs(4.0 * XM_REAL_EPSILON),
 *                                  XmErrBound_Rel(8.0 * XM_REAL_EPSILON));
 * XmCert cert = XM_CERT_BOUNDED;         // 误差界有效；结论未必可判定
 * @endcode
 * 依据：03 篇 §4（BOUNDED = 有有效误差界，但结论未必可判定）。
 */

/**
 * @example 例 6 —— 普通浮点路径的默认态是 UNVERIFIED，判定不足是 INCONCLUSIVE。
 * @code
 * XmErrBound eb = XmErrBound_Abs(0.0);   // 无可认证依据 ⇒ 界为 0 不可用
 * XmCert cert = XM_CERT_UNVERIFIED;      // 默认态：无认证依据
 * XmCert amb  = XM_CERT_INCONCLUSIVE;    // "不知道" ≠ "恰好在边界上"
 * @endcode
 * 依据：03 篇 §4.1（INCONCLUSIVE 不是失败，是"请升级到可验证后端"）。
 */

/**
 * @example 例 7 —— 误差界未知时填 +inf，不填 0、不省略出参。
 * @code
 * XmErrBound eb;
 * eb.abs = std::numeric_limits<double>::infinity();   // "误差界未知"的诚实出口
 * eb.rel = 0.0;
 * @endcode
 * 依据：03 篇 §3.3（XM_OK + +inf 表示误差界未知，禁止与"精确"混淆）。
 */

/**
 * @example 例 8 —— 两段式溢出：写需求数，不写半截结果当成功。
 * @code
 * int32_t n = 0;
 * XmStatus st = XmPoly_Coefs(poly, buf, cap, &n);
 * if (st == XM_OVERFLOW) {                 // 唯一允许读 *n 的两个码之一
 *     std::vector<double> bigger(n);        // 按需求数扩容后重试
 *     st = XmPoly_Coefs(poly, bigger.data(), n, &n);
 * } else if (!XM_SUCCEEDED(st)) {
 *     return st;                            // 其它失败码下 *n 未被改写
 * }
 * @endcode
 * 依据：17 篇 §3.1 两段式失败契约（溢出写需求数，其它失败不写出参）。
 */

/**
 * @example 例 9 —— 编译期封顶：快速构型不得宣称 BOUNDED。
 * @code
 * static_assert(XM_CERT_ALLOW_BOUNDED == 0 || XM_FP_FAST == 0,
 *               "快速浮点模式与 BOUNDED 认证互斥");
 * if (!XmCert_Allowed(XM_CERT_BOUNDED)) { return XM_PRECISION; }
 * @endcode
 * 依据：盒式头 R13（XM_FP_FAST=1 时可声明认证级别封顶）。
 */

/**
 * @example 例 10 —— 精度分档模板化：同一骨架生成三档精度，零运行时分派。
 * @code
 * template <class T> T XmImpl_Norm(const T* v, int32_t n);   // 实现层私有模板
 * XmReal   XmNorm(const XmReal*   v, int32_t n);   // f64：无后缀
 * XmReal32 XmNormF(const XmReal32* v, int32_t n);  // f32：F 前缀
 * XmRealL  XmNormL(const XmRealL*  v, int32_t n);  // f80/f128：L 后缀
 * // 三套入口同源于一份模板骨架 ⇒ 不允许"高精度版本另写一套"
 * @endcode
 * 依据：03 篇 §2.1/§2.2/§8.6（三档显式入口、公共 ABI 不暴露模板、多档必须同源）。
 */

#endif /* XMATH_CORE_PRECISION_H */
