/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GraphShortest.cpp
 *  模块:   sparse（L4 稀疏与图） / path（最短路径）
 *  职责:   Dijkstra（非负权）与 Bellman–Ford（含负环检出）的实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 出队顺序是本层唯一的浮点复现风险点**：优先队列按 **`(dist, nodeId)`
 *      字典序**出队 ⇒ 距离相等时编号小者先出 ⇒ 结果与堆实现无关、逐位可复现
 *      （08 篇 §4.5）。比较键用**非负 double 的 IEEE-754 位型**（非负 ⇒ 位型序
 *      = 数值序）⇒ 绕开 22 篇 §4 禁用的浮点 `==`。
 *
 *      **R2 负权与负环必须可区分**：Dijkstra 遇负权 ⇒ `XM_DOMAIN`（**不是**
 *      "算出负距离"）；Bellman–Ford 检出负环 ⇒ 本层专有码
 *      `XM_SPARSE_NEGATIVE_CYCLE`（与 `XM_DOMAIN` 可区分，08 篇 §6 锚点 16）。
 *
 *      **R3 松弛顺序固定**：Bellman–Ford 按**起点编号升序**遍历每一轮
 *      （08 篇 §4.5）⇒ 浮点加和顺序固定 ⇒ 结果可复现。两段算法的结果缓冲都在
 *      私有缓冲里算好，**成功后才提交**（失败不写出参，22 篇 §3.1）。
 *
 *      **R4 误差界与结果缓冲同生共死**：`err` 与 `distance` / `predecessor` 一样
 *      **成功才写、失败不写**（22 篇 §3.1）——半状态（值更新了、界没更新）比没有
 *      状态更危险（03 篇 §8 范式 9 的同款理由）。Dijkstra 的界由**一遍边扫描**
 *      得到的 `S = Σ|w|` 与顶点数 `n` 闭式给出（Path.h 的数值语义段有推导）；
 *      Bellman–Ford 的界**不可证** ⇒ 恒填 `{+inf,+inf}`（03 篇 §3.3 诚实出口）。
 *
 *      **R5 负环判定走「整数标度的精确判据」（26 篇 A-146）**：浮点判据「第 n 轮
 *      仍可松弛」依赖**可分辨的改进量** ⇒ 环上微小权重被中间求和吞掉时判据**饱和
 *      为假** ⇒ 可达负环漏检（`tinyneg` 族：环 `0→1 (1.0) →2 (−2^-60) →0 (−1.0)`
 *      环总权 `−2^-60 < 0` ⇒ 真值 `−∞`，浮点实现却返回 `XM_OK`）⇒ 返回值**不是**
 *      任何真值的近似 ⇒ 与公共头 `XM_SPARSE_NEGATIVE_CYCLE` 的承诺不符。
 *      ⇒ 现行做法：把**全部有限边权按最小指数标度成精确整数**（f64 是二进有理数
 *      ⇒ 标度后**逐位精确**）⇒ 在**整数域**跑一次 Bellman–Ford ⇒ 用**松弛轮
 *      计数**判据（第 n 轮仍可松弛 ⇒ 存在可达负环）⇒ 整数域无舍入 ⇒ 该判据
 *      **既不误报也不漏报**（教科书判据在整数域的直接落地）。
 *      ⚠ **不能用「按顶点计松弛次数」当判据**：一个顶点在一轮内可被**多条入边**
 *      松弛 ⇒ 次数可达 `n` 而图中**并无**负环（DAG 上的反例见 Path.h 的数值语义
 *      段）⇒ 假阳性；反之负环未必把**同一个**顶点松弛 `n` 次 ⇒ 漏报。
 *      ⚠ **规模闸门**：精确判据的成本在大图上不可接受（`O(V·E)` 次大整数加法）
 *      ⇒ **指数跨度 / 工作量 / 大整数容量**三道闸门任一不过 ⇒ **诚实降级**
 *      （退回浮点判据并在头注释写明「本图未做精确负环判定」）⇒ **不猜**。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/precision、core/status、sparse/graph、sparse/path
 *  导出:   XmSparse_ShortestPathDijkstra、XmSparse_ShortestPathBellmanFord
 *  不变量: ① 不可达顶点距离为 +Inf；② 前驱为 -1 表示无前驱；③ 同输入两次调用
 *          结果逐位相同；④ 成功时 `err` 必被写入，失败时 `err` 保持调用方原值；
 *          ⑤ 精确判定生效时（闸门通过）负环判定与真值一致（无误报、无漏报）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev3  负环判定改「整数标度的精确判据」（26 篇 A-146）：
 *                      边权按最小指数标度成精确整数 ⇒ 整数域 Bellman–Ford ⇒
 *                      松弛轮计数判据（第 n 轮仍可松弛 ⇒ 可达负环）；闸门不过
 *                      ⇒ 诚实降级（退回浮点判据，不猜）
 *      2026-10-24  rev2  两入口加 `XmErrBound* err` 出参（必填；失败不写）：
 *                      Dijkstra 给 E1 前向误差界（γ_{n−1}·S / γ/(1−γ)），
 *                      Bellman–Ford 恒填「误差界未知」（+inf,+inf）
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 最短路径）
 *============================================================================*/
#include "XMath/Sparse/Path.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <bit>
#include <limits>

namespace {

/// 作用域 Arena（异常禁用 ⇒ 用析构保证释放路径唯一）
class ArenaScope {
public:
    ArenaScope()
    {
        (void)XmArena_Create(0, &m_arena);
    }
    ~ArenaScope()
    {
        XmArena_Destroy(m_arena);
    }
    ArenaScope(const ArenaScope&) = delete;
    ArenaScope& operator=(const ArenaScope&) = delete;

    /// 取 Arena 指针（创建失败时为 NULL）
    XmArena* Get() const
    {
        return m_arena;
    }

private:
    XmArena* m_arena = nullptr;
};

/// 从 Arena 取一块 int64 缓冲
XmStatus AllocI64(XmArena* arena, int64_t count, int64_t** out)
{
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(count, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    const XmStatus st2 = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    *out = static_cast<int64_t*>(raw);
    return XM_OK;
}

/// 从 Arena 取一块 double 缓冲
XmStatus AllocF64(XmArena* arena, int64_t count, double** out)
{
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(count, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    const XmStatus st2 = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    *out = static_cast<double*>(raw);
    return XM_OK;
}

/// 从 Arena 取一块字节缓冲（count 个元素、每元素 width 字节）
XmStatus AllocBytes(XmArena* arena, int64_t count, int64_t width, void** out)
{
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(count, width, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    const XmStatus st2 = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    *out = raw;
    return XM_OK;
}

/// 距离的排序键（非负 ⇒ 位型序 = 数值序；NaN 不会出现，见 R1）
uint64_t DistKey(double d)
{
    return std::bit_cast<uint64_t>(d);
}

/// 双精度的**单位舍入** u = 2^-53（= DBL_EPSILON / 2；机器 epsilon 是 2^-52）
///
/// @note 前向误差界的常数：`|fl(Σ) − Σ| ≤ γ_{k−1}·Σ|x_i|`，`γ_j = j·u/(1−j·u)`
///       （03 篇 §3.2 的 E1 舍入 ⇒ 机器 epsilon × 条件数估计）
double UnitRoundoff()
{
    return std::numeric_limits<double>::epsilon() * 0.5;
}

/// γ_j = j·u/(1−j·u)（j ≤ 0 ⇒ 0；j·u ≥ 1 ⇒ +Inf ⇒ 调用方按"不可证"处置）
double GammaOf(double j, double u)
{
    if (j <= 0.0) {
        return 0.0;
    }
    const double ju = j * u;
    if (ju >= 1.0) {
        return std::numeric_limits<double>::infinity();
    }
    return ju / (1.0 - ju);
}

// ─────────────────────────────────────────────────────────────────────────────
// R5：整数标度的**精确**负环判定（26 篇 A-146）
// ─────────────────────────────────────────────────────────────────────────────

/// 指数跨度的闸门上限（最大指数 − 最小指数；超出 ⇒ 诚实降级）
constexpr int64_t kExactSpanMax = 1024;

/// 整数域 Bellman–Ford 的**工作量**闸门（顶点数 × 边数；超出 ⇒ 诚实降级）
constexpr int64_t kExactWorkMax = 1048576;

/// 大整数容量闸门（字数；1 字 = 32 位 ⇒ 64 字 = 2048 位）
constexpr uint32_t kExactCapMaxWords = 64U;

/// 大整数的字宽（位）
constexpr uint32_t kExactLimbBits = 32U;

/// 大整数的字掩码
constexpr uint64_t kExactLimbMask = 0xFFFFFFFFULL;

/// 整数域的一个值：符号 + 幅度（定容字数组，小端）
/// @note `sign = 2` 表示**不可达**（视作 +∞）⇒ 与有限值比较时恒为「更大」
struct BigNum {
    int8_t   sign = 0;       ///< -1 负 / +1 正 / 0 零 / 2 不可达
    uint32_t len  = 0U;      ///< 有效字数
    uint32_t* mag  = nullptr; ///< 幅度字数组（容量由调用方固定）
};

/// 精确负环判定的结论
enum class ExactVerdict {
    kNoCycle,   ///< 精确判定完成：无可达负环
    kHasCycle,  ///< 精确判定完成：有可达负环
    kUndecided  ///< 闸门未通过 / 容量不足 ⇒ **未做**精确判定（调用方走诚实降级）
};

/// 整数域判定的**闸门**与预算
struct ExactPlan {
    int64_t  expMin   = 0;       ///< 最小指数（标度基准）
    int64_t  expMax   = 0;       ///< 最大指数
    uint64_t work     = 0U;      ///< 工作量（顶点数 × 边数）
    uint32_t capWords = 0U;      ///< 大整数容量（字数）
};

/// 幅度比较（无符号字数组；`len` 为有效字数）⇒ -1 / 0 / +1
int MagCompare(const uint32_t* a, uint32_t len_a, const uint32_t* b, uint32_t len_b)
{
    if (len_a != len_b) {
        return (len_a > len_b) ? 1 : -1;
    }
    for (uint32_t i = len_a; i > 0U; --i) {
        const uint32_t x = a[i - 1U];
        const uint32_t y = b[i - 1U];
        if (x != y) {
            return (x > y) ? 1 : -1;
        }
    }
    return 0;
}

/// 幅度加法：`out = a + b`（`out` 不得与 `a` / `b` 重叠）
/// @param[out] out_len 新长度
/// @return false = 容量不足（调用方按闸门降级，不产出截断值）
bool MagAdd(const uint32_t* a, uint32_t len_a, const uint32_t* b, uint32_t len_b, uint32_t* out,
            uint32_t cap, uint32_t* out_len)
{
    const uint32_t len = (len_a > len_b) ? len_a : len_b;
    if (len > cap) {
        return false;
    }
    uint64_t carry = 0U;
    for (uint32_t i = 0U; i < len; ++i) {
        const uint64_t x = (i < len_a) ? a[i] : 0U;
        const uint64_t y = (i < len_b) ? b[i] : 0U;
        const uint64_t sum = x + y + carry;
        out[i] = static_cast<uint32_t>(sum & kExactLimbMask);
        carry = sum >> kExactLimbBits;
    }
    uint32_t used = len;
    if (carry != 0U) {
        if ((len + 1U) > cap) {
            return false;
        }
        out[len] = static_cast<uint32_t>(carry);
        used = len + 1U;
    }
    while ((used > 0U) && (out[used - 1U] == 0U)) {
        --used;
    }
    *out_len = used;
    return true;
}

/// 幅度减法：`out = a − b`（要求 `a ≥ b`；`out` 不得与 `a` / `b` 重叠）
/// @param[out] out_len 新长度
/// @return false = 容量不足
bool MagSub(const uint32_t* a, uint32_t len_a, const uint32_t* b, uint32_t len_b, uint32_t* out,
            uint32_t cap, uint32_t* out_len)
{
    if (len_a > cap) {
        return false;
    }
    int64_t borrow = 0;
    for (uint32_t i = 0U; i < len_a; ++i) {
        const int64_t x = static_cast<int64_t>(a[i]);
        const int64_t y = static_cast<int64_t>((i < len_b) ? b[i] : 0U);
        int64_t diff = x - y - borrow;
        if (diff < 0) {
            diff += (static_cast<int64_t>(1) << kExactLimbBits);
            borrow = 1;
        } else {
            borrow = 0;
        }
        out[i] = static_cast<uint32_t>(diff);
    }
    uint32_t used = len_a;
    while ((used > 0U) && (out[used - 1U] == 0U)) {
        --used;
    }
    *out_len = used;
    return true;
}

/// 复制幅度（`dst` 的容量须 >= `len`）
void BigCopyMag(BigNum& dst, const uint32_t* src, uint32_t len)
{
    for (uint32_t i = 0U; i < len; ++i) {
        dst.mag[i] = src[i];
    }
    dst.len = len;
}

/// 带符号比较（不可达视作 +∞ ⇒ 恒大于任何有限值）
int BigCompare(const BigNum& a, const BigNum& b)
{
    if ((a.sign == 2) || (b.sign == 2)) {
        if (a.sign == b.sign) {
            return 0;
        }
        return (a.sign == 2) ? 1 : -1;
    }
    if (a.sign != b.sign) {
        return (a.sign > b.sign) ? 1 : -1;
    }
    const int mag = MagCompare(a.mag, a.len, b.mag, b.len);
    return (a.sign < 0) ? -mag : mag;
}

/// 带符号加法：`dst = a + b`（`dst` 不得与 `scratch` 重叠）
/// @return false = 容量不足
bool BigAdd(BigNum& dst, const BigNum& a, const BigNum& b, uint32_t* scratch, uint32_t cap)
{
    if (a.sign == 0) {
        BigCopyMag(dst, b.mag, b.len);
        dst.sign = b.sign;
        return true;
    }
    if (b.sign == 0) {
        BigCopyMag(dst, a.mag, a.len);
        dst.sign = a.sign;
        return true;
    }
    if (a.sign == b.sign) {
        uint32_t len = 0U;
        if (!MagAdd(a.mag, a.len, b.mag, b.len, scratch, cap, &len)) {
            return false;
        }
        BigCopyMag(dst, scratch, len);
        dst.sign = a.sign;
        return true;
    }
    const int cmp = MagCompare(a.mag, a.len, b.mag, b.len);
    if (cmp == 0) {
        dst.sign = 0;
        dst.len  = 0U;
        return true;
    }
    uint32_t len = 0U;
    if (cmp > 0) {
        if (!MagSub(a.mag, a.len, b.mag, b.len, scratch, cap, &len)) {
            return false;
        }
        BigCopyMag(dst, scratch, len);
        dst.sign = a.sign;
    } else {
        if (!MagSub(b.mag, b.len, a.mag, a.len, scratch, cap, &len)) {
            return false;
        }
        BigCopyMag(dst, scratch, len);
        dst.sign = b.sign;
    }
    return true;
}

/// 由（尾数, 左移位数）构造：`x = mantissa · 2^shift_bits`（`mantissa` 绝对值 < 2^53）
/// @note 值的位数 ≤ `53 + shift_bits` ⇒ 占用的字数 = `ceil((53+shift_bits)/32)`
///       （**按值算，不按实现的多写一个字算** ⇒ 容量闸门不会被虚高）
/// @note 容量不足时把 `x` 标成「不可达」⇒ 调用方据此按闸门降级
void BigFromShifted(BigNum& x, int64_t mantissa, uint32_t shift_bits, uint32_t cap)
{
    x.sign = 0;
    x.len  = 0U;
    if (mantissa == 0) {
        return;
    }
    const uint64_t mag = (mantissa < 0) ? (~static_cast<uint64_t>(mantissa) + 1ULL)
                                        : static_cast<uint64_t>(mantissa);
    const uint32_t wordShift = shift_bits / kExactLimbBits;
    const uint32_t bitShift  = shift_bits % kExactLimbBits;
    const uint32_t needWords = (53U + shift_bits + 31U) / 32U;
    if (needWords > cap) {
        x.sign = 2;
        return;
    }
    for (uint32_t i = 0U; i < needWords; ++i) {
        x.mag[i] = 0U;
    }
    uint64_t carry = 0U;
    for (uint32_t i = 0U; i < 2U; ++i) {
        const uint64_t cur = (mag >> (kExactLimbBits * i)) & kExactLimbMask;
        const uint64_t shifted = (cur << bitShift) | carry;
        x.mag[wordShift + i] = static_cast<uint32_t>(shifted & kExactLimbMask);
        carry = shifted >> kExactLimbBits;
    }
    if (carry != 0U) {
        // 进位 ⇒ 值跨过第 (wordShift+2) 个字的边界 ⇒ `needWords` 必 > wordShift+2
        if ((wordShift + 2U) >= needWords) {
            x.sign = 2;   // 理论不可达；真发生 ⇒ 容量不足 ⇒ 诚实降级
            return;
        }
        x.mag[wordShift + 2U] = static_cast<uint32_t>(carry);
    }
    x.sign = (mantissa < 0) ? static_cast<int8_t>(-1) : static_cast<int8_t>(1);
    uint32_t len = needWords;
    while ((len > 0U) && (x.mag[len - 1U] == 0U)) {
        --len;
    }
    x.len = len;
}

/// f64 的**精确**分解：`w = mantissa · 2^exponent`（`mantissa` 绝对值 < 2^53）
/// @note 零权重的指数取 0（零不参与指数跨度的统计 ⇒ 免得把标度基准拉低）
/// @return false = `w` 非有限（±Inf / NaN ⇒ 不可精确标度 ⇒ 调用方降级）
bool DecomposeFinite(double w, int64_t* mantissa, int64_t* exponent)
{
    const uint64_t bits = std::bit_cast<uint64_t>(w);
    const uint64_t signBit = bits >> 63;
    const uint64_t expField = (bits >> 52) & 0x7FFULL;
    const uint64_t frac = bits & 0xFFFFFFFFFFFFFULL;
    if (expField == 0x7FFULL) {
        return false;   // ±Inf / NaN
    }
    uint64_t mag = 0U;
    int64_t exp = 0;
    if (expField == 0ULL) {
        mag = frac;                      // 次正规数：w = frac · 2^-1074
        exp = -1074;
    } else {
        mag = (1ULL << 52) | frac;       // 正规数：w = mag · 2^(expField − 1075)
        exp = static_cast<int64_t>(expField) - 1075;
    }
    if (mag == 0ULL) {
        *mantissa = 0;
        *exponent = 0;
        return true;
    }
    *mantissa = (signBit != 0ULL) ? -static_cast<int64_t>(mag) : static_cast<int64_t>(mag);
    *exponent = exp;
    return true;
}

/// 扫描边权：取**指数跨度**（零权重不计入）
/// @return false = 存在 ±Inf（不可精确标度 ⇒ 调用方走诚实降级）
bool ScanWeightExponents(const xm::sparse::GraphView& view, int64_t* expMin, int64_t* expMax)
{
    bool have = false;
    int64_t lo = 0;
    int64_t hi = 0;
    for (int64_t r = 0; r < view.n; ++r) {
        const int64_t beg = view.RowBegin(r);
        const int64_t end = view.RowEnd(r);
        for (int64_t k = beg; k < end; ++k) {
            int64_t mantissa = 0;
            int64_t exponent = 0;
            if (!DecomposeFinite(view.Val(k), &mantissa, &exponent)) {
                return false;
            }
            if (mantissa == 0) {
                continue;   // 零权重不参与跨度统计
            }
            if (!have) {
                lo = exponent;
                hi = exponent;
                have = true;
            } else {
                if (exponent < lo) {
                    lo = exponent;
                }
                if (exponent > hi) {
                    hi = exponent;
                }
            }
        }
    }
    *expMin = lo;
    *expMax = hi;
    return true;
}

/// 计算整数域判定的**闸门**（指数跨度 + 工作量 + 大整数容量）
/// @return false = 闸门未通过 ⇒ 走诚实降级（**不猜**）
bool PlanExactCheck(int64_t n, int64_t nnz, int64_t expMin, int64_t expMax, ExactPlan* plan)
{
    const int64_t span = expMax - expMin;   // 指数跨度（非负；无非零权重时为 0）
    if (span > kExactSpanMax) {
        return false;
    }
    const uint64_t work = static_cast<uint64_t>(n) * static_cast<uint64_t>(nnz);
    if (work > static_cast<uint64_t>(kExactWorkMax)) {
        return false;
    }
    // 位预算：|W| < 2^(53+span+1)；累加量 ≤ 链长 × |W|，链长 ≤ 总松弛次数 ≤ work
    uint64_t extra = 0U;
    for (uint64_t w = work; w > 1U; w >>= 1) {
        ++extra;   // ceil(log2(work))
    }
    const uint64_t bits = 55U + static_cast<uint64_t>(span) + extra;
    const uint64_t capWords = (bits + 31U) / 32U;
    if (capWords > static_cast<uint64_t>(kExactCapMaxWords)) {
        return false;
    }
    plan->expMin   = expMin;
    plan->expMax   = expMax;
    plan->work     = work;
    plan->capWords = static_cast<uint32_t>(capWords);
    return true;
}

/// 整数域 Bellman–Ford：**松弛轮计数**判据（第 n 轮仍可松弛 ⇒ 存在可达负环）
/// @note 整数域 ⇒ 每次加法与比较都**精确** ⇒ 该判据**无误报、也不漏报**
/// @note 松弛顺序与浮点路径一致（起点编号升序、行内 CSR 序）⇒ 行为可复现
ExactVerdict ExactNegativeCycleCheck(const xm::sparse::GraphView& view, int64_t source,
                                     const ExactPlan& plan, XmArena* arena)
{
    const int64_t n   = view.n;
    const uint32_t cap = plan.capWords;

    // 分配：顶点槽（BigNum 头）+ 每顶点的幅度段 + 三段暂存
    void* slotRaw = nullptr;
    XmStatus st = AllocBytes(arena, n, static_cast<int64_t>(sizeof(BigNum)), &slotRaw);
    if (!XM_SUCCEEDED(st)) {
        return ExactVerdict::kUndecided;
    }
    BigNum* slots = static_cast<BigNum*>(slotRaw);
    void* magRaw = nullptr;
    st = AllocBytes(arena, n * static_cast<int64_t>(cap), static_cast<int64_t>(sizeof(uint32_t)),
                    &magRaw);
    if (!XM_SUCCEEDED(st)) {
        return ExactVerdict::kUndecided;
    }
    uint32_t* magBase = static_cast<uint32_t*>(magRaw);
    void* scratchRaw = nullptr;
    st = AllocBytes(arena, 3 * static_cast<int64_t>(cap), static_cast<int64_t>(sizeof(uint32_t)),
                    &scratchRaw);
    if (!XM_SUCCEEDED(st)) {
        return ExactVerdict::kUndecided;
    }
    uint32_t* scratch = static_cast<uint32_t*>(scratchRaw);

    for (int64_t v = 0; v < n; ++v) {
        slots[v].sign = 2;   // 不可达
        slots[v].len  = 0U;
        slots[v].mag  = magBase + v * static_cast<int64_t>(cap);
    }
    slots[source].sign = 0;   // 源点距离 0
    slots[source].len  = 0U;

    uint32_t* weightBuf = scratch;                    // 边权的整数标度值
    uint32_t* candBuf   = scratch + cap;              // 候选值
    uint32_t* addBuf    = scratch + 2U * cap;         // 加法中间量

    int64_t relaxRounds = 0;
    for (int64_t iter = 0; iter < n; ++iter) {
        bool changed = false;
        for (int64_t u = 0; u < n; ++u) {
            if (slots[u].sign == 2) {
                continue;   // 不可达
            }
            const int64_t beg = view.RowBegin(u);
            const int64_t end = view.RowEnd(u);
            for (int64_t k = beg; k < end; ++k) {
                const int64_t v = view.Col(k);
                int64_t mantissa = 0;
                int64_t exponent = 0;
                if (!DecomposeFinite(view.Val(k), &mantissa, &exponent)) {
                    return ExactVerdict::kUndecided;   // ±Inf（闸门已排除，兜底）
                }
                // 零权重的移位无意义（值恒为 0）⇒ 取 0，避免负移位
                const uint32_t shift =
                    (mantissa == 0) ? 0U : static_cast<uint32_t>(exponent - plan.expMin);
                BigNum weight;
                weight.sign = 0;
                weight.len  = 0U;
                weight.mag  = weightBuf;
                BigFromShifted(weight, mantissa, shift, cap);
                if (weight.sign == 2) {
                    return ExactVerdict::kUndecided;   // 容量不足
                }
                BigNum cand;
                cand.sign = 0;
                cand.len  = 0U;
                cand.mag  = candBuf;
                if (!BigAdd(cand, slots[u], weight, addBuf, cap)) {
                    return ExactVerdict::kUndecided;   // 容量不足
                }
                if (BigCompare(cand, slots[v]) < 0) {
                    BigCopyMag(slots[v], cand.mag, cand.len);
                    slots[v].sign = cand.sign;
                    changed = true;
                }
            }
        }
        if (!changed) {
            break;   // 收敛 ⇒ 无可达负环
        }
        ++relaxRounds;
    }
    // 第 n 轮仍可松弛 ⇒ 存在从源点可达的负环（整数域 ⇒ 判据精确）
    return (relaxRounds >= n) ? ExactVerdict::kHasCycle : ExactVerdict::kNoCycle;
}

} // namespace

XmStatus XmSparse_ShortestPathDijkstra(const XmGraph* g, int64_t source, double* distance,
                                        int64_t* predecessor, XmErrBound* err)
{
    if ((g == nullptr) || (g->adjacency == nullptr) || (distance == nullptr) ||
        (predecessor == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(g->adjacency);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    const xm::sparse::GraphView view = xm::sparse::MakeView(*g->adjacency);
    const int64_t n                    = view.n;
    if ((source < 0) || (source >= n)) {
        return XM_BAD_PARAM;
    }
    // 权值守卫：NaN 判坏参数；负权判值域外（Dijkstra 不适用）
    // 同一遍扫描累加 S = Σ_{所有边}|w|（误差界的全域保守和；w >= 0 ⇒ |w| = w；
    // 溢出 ⇒ S = +Inf ⇒ 绝对界退化为「误差界未知」，03 篇 §3.3）
    double weightSum = 0.0;
    for (int64_t r = 0; r < n; ++r) {
        const int64_t beg = view.RowBegin(r);
        const int64_t end = view.RowEnd(r);
        for (int64_t k = beg; k < end; ++k) {
            const double w = view.Val(k);
            if (Xm_IsNaN(w)) {
                return XM_BAD_PARAM;
            }
            if (w < 0.0) {
                return XM_DOMAIN;   // 负权 ⇒ 不是"算出负距离"，是算法不适用
            }
            weightSum += w;
        }
    }

    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    double* dist = nullptr;
    int64_t* pred = nullptr;
    XmStatus st = AllocF64(scope.Get(), n, &dist);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &pred);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t v = 0; v < n; ++v) {
        dist[v] = std::numeric_limits<double>::infinity();
        pred[v] = -1;
    }
    dist[source] = 0.0;

    // 堆容量：每条边至多入堆一次 ⇒ 条目数 + 1 足够
    void* heapRaw = nullptr;
    int64_t bytes = 0;
    st = xm::sparse::CheckedBytes(view.nnz + 1,
                                   static_cast<int64_t>(sizeof(xm::sparse::NodeHeap::Entry)), &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmArena_Alloc(scope.Get(), static_cast<size_t>(bytes), &heapRaw);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::sparse::NodeHeap heap;
    heap.Init(heapRaw, view.nnz + 1);
    heap.Push(DistKey(0.0), source);

    uint64_t key  = 0;
    int64_t  node = 0;
    while (heap.Pop(&key, &node)) {
        if (key != DistKey(dist[node])) {
            continue;   // 过期条目（距离已被更短的路径改写）
        }
        const int64_t beg = view.RowBegin(node);
        const int64_t end = view.RowEnd(node);
        for (int64_t k = beg; k < end; ++k) {
            const int64_t v = view.Col(k);
            const double nd  = dist[node] + view.Val(k);
            if (nd < dist[v]) {
                dist[v] = nd;
                pred[v] = node;
                heap.Push(DistKey(nd), v);
            }
        }
    }

    for (int64_t v = 0; v < n; ++v) {
        distance[v]    = dist[v];
        predecessor[v] = pred[v];
    }
    // 误差界（Path.h 数值语义段）：E1 舍入的前向误差界
    //   |fl(Σ) − Σ| ≤ γ_{k−1}·Σ|x_i|，γ_j = j·u/(1−j·u)，u = 2^-53；
    //   路径是简单路径 ⇒ k ≤ n−1 ⇒ γ_{n−1}；Σ|x_i| ≤ Σ_{所有边}|w| = S。
    // 相对界：边权非负 ⇒ 求和无相消（E2 不适用）⇒ rel = γ/(1−γ)（与 S 无关）。
    const double unitRoundoff = UnitRoundoff();
    const double gammaPath    = GammaOf(static_cast<double>(n - 1), unitRoundoff);
    // S 的**可证上界**：浮点累加可能略低于精确和（`|fl(Σ) − Σ| ≤ γ_{m−1}·Σ`）
    // ⇒ 除以 (1−γ_{m−1}) 取上界（m = 边数），否则发布的绝对界会差一个相对
    // O(m·u) 的量 ⇒ 严格地说可能不是上界。
    const double gammaEdges = GammaOf(static_cast<double>(view.nnz - 1), unitRoundoff);
    if (Xm_IsInf(gammaPath) || Xm_IsInf(gammaEdges)) {
        // 规模超出可证范围 ⇒ 诚实退化为「误差界未知」
        err->abs = std::numeric_limits<double>::infinity();
        err->rel = std::numeric_limits<double>::infinity();
    } else {
        err->abs = gammaPath * weightSum / (1.0 - gammaEdges);
        err->rel = gammaPath / (1.0 - gammaPath);
    }
    return XM_OK;
}

XmStatus XmSparse_ShortestPathBellmanFord(const XmGraph* g, int64_t source, double* distance,
                                           int64_t* predecessor, XmErrBound* err)
{
    if ((g == nullptr) || (g->adjacency == nullptr) || (distance == nullptr) ||
        (predecessor == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(g->adjacency);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    const xm::sparse::GraphView view = xm::sparse::MakeView(*g->adjacency);
    const int64_t n                    = view.n;
    if ((source < 0) || (source >= n)) {
        return XM_BAD_PARAM;
    }
    for (int64_t r = 0; r < n; ++r) {
        const int64_t beg = view.RowBegin(r);
        const int64_t end = view.RowEnd(r);
        for (int64_t k = beg; k < end; ++k) {
            if (Xm_IsNaN(view.Val(k))) {
                return XM_BAD_PARAM;
            }
        }
    }

    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    double* dist = nullptr;
    int64_t* pred = nullptr;
    XmStatus st = AllocF64(scope.Get(), n, &dist);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &pred);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t v = 0; v < n; ++v) {
        dist[v] = std::numeric_limits<double>::infinity();
        pred[v] = -1;
    }
    dist[source] = 0.0;

    // ── R5：整数标度的**精确**负环判定（闸门通过时；26 篇 A-146）──
    // 判据：边权按最小指数标度成精确整数 ⇒ 整数域 Bellman–Ford ⇒ 松弛轮计数
    // （第 n 轮仍可松弛 ⇒ 存在可达负环）。整数域无舍入 ⇒ 判据**无误报、无漏报**。
    // 闸门（指数跨度 / 工作量 / 大整数容量）任一不过 ⇒ **诚实降级**：退回下面的
    // 浮点判据（头注释写明「本图未做精确负环判定」）⇒ **不猜**。
    bool exactDecided = false;
    {
        int64_t expMin = 0;
        int64_t expMax = 0;
        ExactPlan plan;
        if (ScanWeightExponents(view, &expMin, &expMax) &&
            PlanExactCheck(n, view.nnz, expMin, expMax, &plan)) {
            const ExactVerdict verdict = ExactNegativeCycleCheck(view, source, plan, scope.Get());
            if (verdict == ExactVerdict::kHasCycle) {
                return XM_SPARSE_NEGATIVE_CYCLE;   // 失败不写出参（22 篇 §3.1）
            }
            // 精确判定生效 ⇒ 浮点判据不再参与裁决（否则舍入噪声会造成**假阳性**）
            exactDecided = (verdict == ExactVerdict::kNoCycle);
        }
    }

    // 松弛：按起点编号升序遍历（08 篇 §4.5 的固定顺序）
    for (int64_t iter = 0; iter < (n - 1); ++iter) {
        bool changed = false;
        for (int64_t u = 0; u < n; ++u) {
            if (Xm_IsInf(dist[u])) {
                continue;   // 不可达
            }
            const int64_t beg = view.RowBegin(u);
            const int64_t end = view.RowEnd(u);
            for (int64_t k = beg; k < end; ++k) {
                const int64_t v = view.Col(k);
                const double nd  = dist[u] + view.Val(k);
                if (nd < dist[v]) {
                    dist[v] = nd;
                    pred[v] = u;
                    changed = true;
                }
            }
        }
        if (!changed) {
            break;
        }
    }
    // 负环检出（**仅在未做精确判定时**走浮点判据）：第 n 轮仍可松弛 ⇒ 存在从源点
    // 可达的负环。精确判定生效时该判据被上方的整数域结论取代（R5）。
    if (!exactDecided) {
        for (int64_t u = 0; u < n; ++u) {
            if (Xm_IsInf(dist[u])) {
                continue;
            }
            const int64_t beg = view.RowBegin(u);
            const int64_t end = view.RowEnd(u);
            for (int64_t k = beg; k < end; ++k) {
                const int64_t v = view.Col(k);
                const double nd  = dist[u] + view.Val(k);
                if (nd < dist[v]) {
                    return XM_SPARSE_NEGATIVE_CYCLE;   // 专门的失败码（与 XM_DOMAIN 可区分）
                }
            }
        }
    }

    for (int64_t v = 0; v < n; ++v) {
        distance[v]    = dist[v];
        predecessor[v] = pred[v];
    }
    // 误差界：03 篇 §3.3 的诚实出口 —— 恒填 {+inf,+inf}（「误差界未知」）。
    // 理由见 Path.h 的数值语义段：① 负权 ⇒ E2 消去 ⇒ 相对界无界；② 距离链**不是
    // 简单路径**（同一条边可在不同轮次被反复松弛 ⇒ 链长可达 (n−1)²）⇒ 教科书式
    // `γ_{k−1}·Σ|x_i|` **不适用**；③ **闸门之上的图未做精确负环判定** ⇒ 可达负环
    // 可能不被检出 ⇒ 返回的距离可能**不是**真实最短距离的近似 ⇒ 绝对界同样不可证
    // ⇒ **不写假界**。
    err->abs = std::numeric_limits<double>::infinity();
    err->rel = std::numeric_limits<double>::infinity();
    return XM_OK;
}
