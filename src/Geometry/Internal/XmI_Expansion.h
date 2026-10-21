/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Expansion.h
 *  模块:   geometry（L10 计算几何） / internal（展开算术内核）
 *  职责:   Shewchuk 式展开（expansion）算术的层内私有声明
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **展开算术是本层的正确性支点，但它是实现手段、不是契约**（`txt/XMath/
 *      14_L10计算几何设计.md §1.3`）：谓词内核放在 `src/Geometry/Internal/`，
 *      **不外泄为公共 API** ⇒ 故本头是私有头（`XmI` 前缀），公共 ABI 里没有
 *      任何展开类型（00 篇 ADR-2）。
 *
 *      **代码是自建的，不是抄来的**（14 篇 §1.4）：生态里主流实现（CGAL）多数包
 *      为 GPL/LGPL，闭源嵌入有许可风险 ⇒ 本层的正确性支点必须是**自建 / 独立
 *      实现**的自适应精确算术内核。底层原语（无误差和、无误差积、分裂）都是
 *      IEEE-754 的标准误差自由变换（error-free transformation），可由
 *      《`01_研究/02 篇 §L10`》的"必须自建 / 移植"清单逐条核对。
 *
 *      **展开 = 若干 double 的精确和**：每个分量是互不重叠（non-overlapping）
 *      的二进制片段，全部分量之和**精确**等于那个有理数 ⇒ 其符号即真值的符号。
 *      符号判定因此是**精确**的，而不是"算得很准"。
 *------------------------------------------------------------------------------
 *  依赖:   无（仅标准整型与 <cstdint>）
 *  导出:   kUnitRoundoff、TwoSum、TwoDiff、TwoProduct、Split、Expansion、
 *          ExpansionProduct、TotalOrderKey、IsZeroBit
 *  不变量: ① TwoSum/TwoDiff/TwoProduct 的输出满足 s + e == a + b（精确）；
 *          ② Expansion::Normalize 之后分量互不重叠；③ 溢出只置标志位，
 *          **不**产生错误结果（调用方据此诚实不判定）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 展开算术内核）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_INTERNAL_XMI_EXPANSION_H
#define XMATH_GEOMETRY_INTERNAL_XMI_EXPANSION_H

#include <bit>
#include <cstdint>

namespace xm::geom {

/// IEEE-754 双精度的单位舍入 u = 2^-53（最坏情况的相对舍入因子）
constexpr double kUnitRoundoff = 1.11022302462515654042363156809025e-16;

/// 判定是否为 ±0（**位型**判定，不用浮点比较：22 篇 §4 禁浮点 == 作逻辑判断）
/// @note 展开分量为零是**结构性**事实（该片段在精确和中不贡献），不是"接近零"
///       的近似判断 ⇒ 位型判定在这里是恰当的，不是对"有界判零"的绕过。
inline bool IsZeroBit(double x)
{
    return (std::bit_cast<uint64_t>(x) & 0x7FFFFFFFFFFFFFFFULL) == 0ULL;
}

/// double 的**全序**键（先符号位、再幅值）：把 IEEE-754 位型映射成单调序列
/// @note 用途：排序与去重必须按**位型**建立全序，否则 `-0.0` 与 `+0.0` 的相对
///       次序依赖排序实现 ⇒ 破坏位级可复现（14 篇 §4.6 / 03 篇 §6）。
inline uint64_t TotalOrderKey(double x)
{
    const uint64_t u = std::bit_cast<uint64_t>(x);
    return ((u & 0x8000000000000000ULL) != 0ULL) ? ~u : (u | 0x8000000000000000ULL);
}

/// 无误差和：a + b = s + e 精确成立（Knuth 2Sum，6 次浮点运算）
/// @note 精确性要求：s 不溢出（IEEE-754 有限输入且 |a+b| 有限时恒成立）。
void TwoSum(double a, double b, double* s, double* e);

/// 无误差差：a - b = s + e 精确成立
void TwoDiff(double a, double b, double* s, double* e);

/// 无误差积：a * b = p + e 精确成立（Dekker 分裂法）
/// @note 精确性要求：分裂不溢出（|a|·2^27 与 |b|·2^27 有限）、乘积不溢出/下溢。
void TwoProduct(double a, double b, double* p, double* e);

/// Dekker 分裂：a = hi + lo，且 hi 与 lo 的二进制指数相差 27 位
void Split(double a, double* hi, double* lo);

/**
 * @brief 展开（expansion）：若干 double 的**精确**和，分量互不重叠。[INTERNAL]
 * @note 分量的**存储顺序不保证**（归一后按幅值排序，运算后可能乱序）⇒ 取符号
 *       一律走 Sign()，不要依赖下标顺序。
 * @note 容量上限 kMaxLen：超出时置溢出标志位而**不**给出错误结果 ⇒ 调用方据此
 *       诚实不判定（宁可报"不知道"，也不给可能错的符号）。
 */
class Expansion {
public:
    /// 分量容量上限（内存在栈上，1024 个 double = 8 KiB）
    /// @note **取 1024 的理由**：insphere 的判据是 5×5 行列式（**五次齐次**），
    ///       精确回退要维护 "|A|²（三个平方之和） × det3（六个三因子积之和）" 这类
    ///       乘积 ⇒ 归一前的原始分量峰值实测在 400 以上（512 过于紧邻）。容量只
    ///       增不减 ⇒ 溢出标志位仍是唯一的失败出口（宁可报不知道，也不给错符号）。
    static constexpr int kMaxLen = 1024;

    Expansion() = default;

    /// 清空
    void Clear();

    /// 分量个数
    int Size() const;

    /// 分量数组（只读）
    const double* Data() const;

    /// 是否发生过容量溢出（true ⇒ 结果不可信，调用方须诚实不判定）
    bool Overflowed() const;

    /// 置为单个分量
    void SetSingle(double v);

    /// 追加**原始**分量（不做归一；调用方须自行 Normalize）
    void PushRaw(double v);

    /// 归一：按幅值排序 + 蒸馏 ⇒ 得到互不重叠的展开
    void Normalize();

    /// 精确并入 (a + b)
    void AddTwoSum(double a, double b);

    /// 精确并入 (a * b)
    void AddTwoProduct(double a, double b);

    /// 精确并入另一个展开
    void AddExpansion(const Expansion& other);

    /// 精确地整体乘以一个 double
    void Scale(double b);

    /// 取负（精确）
    void Negate();

    /// 精确符号：-1 / 0 / +1
    int Sign() const;

    /// 折叠为 double（**有损**，仅用于回报幅度）
    double ToDouble() const;

    /// 非重叠自检：最大分量是否严格压过其余分量幅值之和
    /// @note true ⇒ 最大分量的符号即整个展开的符号（自洽）；false ⇒ 判据失效，
    ///       调用方须诚实不判定。
    bool IsConsistent() const;

    /// 全部分量是否有限（false ⇒ 算术前提被破坏，结论不可信）
    bool AllFinite() const;

private:
    double c_[kMaxLen];  ///< 分量数组
    int len_;            ///< 分量个数
    bool overflow_;      ///< 容量溢出标志
};

/// 精确乘积：out = a * b（两个展开的乘积）
void ExpansionProduct(const Expansion& a, const Expansion& b, Expansion* out);

}  // namespace xm::geom

#endif /* XMATH_GEOMETRY_INTERNAL_XMI_EXPANSION_H */
