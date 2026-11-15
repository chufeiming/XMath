/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BigRealMpfr.cpp
 *  模块:   arith（L0 精确与任意精度算术） / backend（MPFR 多精度实数后端）
 *  职责:   XmBigReal 在 MPFR 构型下的算术、比较与转换内核（正确舍入）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 后端只换「算术内核」，不换「表示」**：公共句柄仍是不透明的
 *      `XmBigRealOpaque`，内部仍以 `XmBigRealRep`（符号 + 精度 + 二进制指数 +
 *      尾数 + 模式 + 降级留痕）承载值 ⇒ **公共 ABI 零漂移**，且 53 位回退路径
 *      （`BigReal.cpp` 的帧 + 舍入内核）**逐字未动**（04 篇 §4.3 纪律 5）。
 *
 *      **R2 MPFR 负责「正确舍入」，误差界因此只剩一项**：操作数在结果精度 p 内
 *      **精确可表示** ⇒ MPFR 的结果就是「精确结果在 p 位网格上的正确舍入」⇒
 *      舍入误差 ≤ `k·ulp_p(结果)`（k = ½（就近）或 1（定向 / 远离零））⇒
 *      **没有**回退路径那条「对齐截断残差」第二项 ⇒ 界**更紧**且**可证**。
 *
 *      **R3 「是否发生舍入」用两次定向舍入判定**：令 `up` = 结果向 +∞ 的舍入、
 *      `down` = 结果向 -∞ 的舍入（MPFR 对两者都是**正确舍入**）⇒
 *      `up == down` **当且仅当**精确结果恰落在 p 位网格上 ⇒ 这就是
 *      「未发生任何舍入」的**可判定**判据（04 篇 §4.4 纪律 8 的可判定性来源）。
 *      ⚠ **为什么不用「就近舍入后再比较」**：就近舍入在某些输入上会与向上舍入
 *      取到同一个格点 ⇒ 那个判据**判不出**「已舍入」⇒ 会给出**假精确**陈述。
 *
 *      **R4 五值舍入模式与 MPFR 的四种基本模式**不是一一对应**：「远离零」在
 *      MPFR 侧由**两次定向舍入组合**实现（结果为正取 `up`、为负取 `down`）⇒
 *      **不依赖** MPFR 的 `MPFR_RNDA`（该模式是 MPFR 4.1 才有的扩展，且其
 *      在算术函数上的语义本仓不逐版本核对）⇒ 本实现**跨 MPFR 版本一致**。
 *      ⇒ 映射表：就近取偶 → 就近；向零 → 向零；向 +∞ → 向 +∞；向 -∞ → 向 -∞；
 *      **远离零 → 组合（两次定向舍入）**。⚠ 「组合」**不是**「先就近再调整」
 *      那种会掉精度的做法：两次舍入各自都是**正确舍入** ⇒ 结果仍是**正确舍入**
 *      的远离零值（误差 ≤ 1 ulp，与定向模式同档）。
 *
 *      **R5 次正规数**：MPFR **不支持次正规数**（指数域无下溢段）⇒ 但本层的
 *      值域是「二进有理数 × 无界指数」，f64 的次正规区间（指数 ≤ -1022）在
 *      MPFR 侧被**精确表示**（指数域远宽于 f64）⇒ **进出皆精确、无差异**。
 *      而「实数 → f64」时**落在次正规区间的值仍按本层既有口径判域外**
 *      （`XM_DOMAIN`）—— 该口径由调用方（`Convert.cpp`）按指数判定，本后端
 *      **不**改变它。⚠ **NaN**：MPFR 只有一种 NaN 且**符号位未指定** ⇒ 本后端
 *      **不**把 NaN 的符号位或载荷当语义（NaN 入参一律在调用方判坏参数）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、arith/internal/types、arith/internal/bigrealcore、
 *          MPFR（仅 XM_HAVE_MPFR 构型）
 *  导出:   xm::arith 命名空间内的 MPFR 后端原语（声明见 Internal/BigRealMpfr.hpp）
 *  不变量: ① 操作数装载**精确**（精度 ≥ 源有效位 ⇒ 无舍入）；② 结果的尾数
 *          恒为 p 位且最高位规范化置 1；③ 零的唯一表示是 sign == 0；
 *          ④ 失败路径不写调用方出参
 *  线程:   confined（函数本身无状态；写入的 Rep 由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev1  初版（W-R12-BIGNUM：XmBigReal 的 MPFR 后端）
 *============================================================================*/

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

#include "Arith/Internal/ArithNum.hpp"
#include "Arith/Internal/BigRealCore.hpp"
#include "Arith/Internal/BigRealMpfr.hpp"
#include "Arith/Internal/Types.hpp"

#if XM_HAVE_MPFR
#include <mpfr.h>
#endif

namespace xm {
namespace arith {

#if XM_HAVE_MPFR

namespace {

/// 移位步长（位）：2^20
/// @note 分段移位 ⇒ **不依赖 `long` 的宽度**（Windows 的 long 是 32 位）。
constexpr int64_t kXmIMpfrShiftStep = 1 << 20;

/// 把 2^e 乘到 mpfr 值上（分段 ⇒ 与平台的 long 宽度无关）
/// @note 乘 2 的幂是**精确**操作（不损失有效位）⇒ 舍入模式无关。
void MulPow2(mpfr_ptr x, int64_t e)
{
    while (e > kXmIMpfrShiftStep) {
        mpfr_mul_2ui(x, x, static_cast<unsigned long>(kXmIMpfrShiftStep), MPFR_RNDN);
        e -= kXmIMpfrShiftStep;
    }
    while (e < -kXmIMpfrShiftStep) {
        mpfr_div_2ui(x, x, static_cast<unsigned long>(kXmIMpfrShiftStep), MPFR_RNDN);
        e += kXmIMpfrShiftStep;
    }
    if (e > 0) {
        mpfr_mul_2ui(x, x, static_cast<unsigned long>(e), MPFR_RNDN);
    } else if (e < 0) {
        mpfr_div_2ui(x, x, static_cast<unsigned long>(-e), MPFR_RNDN);
    }
}

/// 把「小端序的 64 位字数组」按 32 位块装载进 mpfr（**精确**）
/// @param[in]  limbs 尾数字（小端序；字 0 是最低位）
/// @param[in]  nlimbs 字数
/// @param[out] out   目标（精度须 ≥ 有效位 ⇒ 装载无舍入）
/// @note **为什么按 32 位块**：`mpfr_add_ui` 的增量是 `unsigned long`，在
///       LLP64（Windows）上只有 32 位 ⇒ 用 32 位块 ⇒ 跨平台逐位一致（03 篇 §6）。
void LoadLimbs(const uint64_t* limbs, int32_t nlimbs, mpfr_ptr out)
{
    mpfr_set_ui(out, 0, MPFR_RNDN);
    for (int32_t i = nlimbs - 1; i >= 0; --i) {
        const uint64_t w = limbs[i];
        const uint32_t hi = static_cast<uint32_t>(w >> 32);
        const uint32_t lo = static_cast<uint32_t>(w & 0xFFFFFFFFULL);
        mpfr_mul_2ui(out, out, 32, MPFR_RNDN);
        mpfr_add_ui(out, out, static_cast<unsigned long>(hi), MPFR_RNDN);
        mpfr_mul_2ui(out, out, 32, MPFR_RNDN);
        mpfr_add_ui(out, out, static_cast<unsigned long>(lo), MPFR_RNDN);
    }
}

/// 把实数的 Rep 装载进 mpfr（**精确**）
/// @note 尾数恒为 p 位且最高位置 1 ⇒ 在精度 p 的 mpfr 里**精确可表示**
///       ⇒ 装载**不发生舍入**（装载本身不会引入误差）。
void LoadRep(const XmBigRealRep* rep, mpfr_ptr out)
{
    if (rep->sign == 0) {
        mpfr_set_zero(out, 0);
        return;
    }
    LoadLimbs(rep->limbs, XmI_BigRealWords(rep->prec), out);
    MulPow2(out, rep->exp2 - static_cast<int64_t>(rep->prec));
    if (rep->sign < 0) {
        mpfr_neg(out, out, MPFR_RNDN);
    }
}

/// 把整数幅值装载进 mpfr（**精确**；值 = 幅值）
void LoadMag(const XmBigIntRep* mag, mpfr_ptr out)
{
    LoadLimbs(mag->limbs, mag->nlimbs, out);
}

/// 把 mpfr 值导出成实数的 Rep（**精确**）
/// @param[in]  x    源值（二进有理数，有效位 ≤ prec ⇒ 可精确导出）
/// @param[in]  prec 目标精度（位，≥ 2）
/// @param[in]  rnd  该值携带的舍入模式
/// @param[out] rep  产出的 Rep（尾数缓冲由调用方释放；失败时不写）
/// @note **为什么走二进制数字串**：MPFR 的公开接口里没有「导入 / 导出尾数」的
///       原语（`mpfr_import` / `mpfr_export` **不在** MPFR 4.2 的公开面）⇒
///       用 base=2 的 `mpfr_get_str` 取**精确**的二进制展开（base 2 恒精确），
///       再逐位填进尾数 ⇒ 不依赖任何第三方尾数搬运原语。
/// @note 指数口径：MPFR 的 `mpfr_get_str` 给出「值 = 0.数字 × 2^exp」⇒
///       本层的 `exp2`（值 = 尾数 × 2^(exp2−prec)）**恒等于**该 exp。
XmStatus StoreRep(mpfr_srcptr x, int32_t prec, int8_t rnd, XmBigRealRep* rep)
{
    if (mpfr_zero_p(x)) {
        return XmI_BigRealMakeRep(0, prec, 0, rnd, nullptr, 0, rep);
    }
    /* 缓冲：n 位数字 + 可选负号 + 终止 NUL（`mpfr_get_str` 的 n **只计数字**，
     *   不计负号与 NUL ⇒ 容量须留 3 字节余量） */
    const size_t cap = static_cast<size_t>(prec) + 4u;
    char* buf = nullptr;
    XmStatus st = XmMem_Alloc(cap, reinterpret_cast<void**>(&buf));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    mpfr_exp_t exp = 0;
    /* ⚠ **n 必须正好取 prec**：`mpfr_get_str` 会**写满 n 位**（不足处补尾零）⇒
     *   若把 n 取成 prec+8，写回的数字串会多出 8 位尾零 ⇒ 破坏「尾数恰 prec 位」
     *   的不变量（值 = 尾数 × 2^(exp2−prec)）⇒ 展开长度检查会误判为数值失效。 */
    const char* s = mpfr_get_str(buf, &exp, 2, static_cast<size_t>(prec), x, MPFR_RNDN);
    if (s == nullptr) {
        XmMem_Free(buf);
        return XM_NUMERIC; /* 缓冲不足（理论不可达：数字位数 = prec） */
    }
    int32_t idx = 0;
    int8_t sign = 1;
    if (s[0] == '-') {
        sign = -1;
        idx = 1;
    }
    const size_t ndigits = std::strlen(s + static_cast<size_t>(idx));
    if ((ndigits == 0u) || (ndigits > static_cast<size_t>(prec))) {
        XmMem_Free(buf);
        return XM_NUMERIC;
    }
    st = XmI_BigRealMakeRep(sign, prec, 0, rnd, nullptr, 0, rep);
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(buf);
        return st;
    }
    for (size_t k = 0; k < ndigits; ++k) {
        const char ch = s[static_cast<size_t>(idx) + k];
        if (ch == '1') {
            const size_t bit = ndigits - 1u - k;
            rep->limbs[bit / 64u] |= (1ULL << (bit % 64u));
        } else if (ch != '0') {
            XmMem_Free(rep->limbs);
            rep->limbs = nullptr;
            XmMem_Free(buf);
            return XM_NUMERIC;
        }
    }
    XmMem_Free(buf);
    /* 归一化到 p 位：尾数左移 (prec − ndigits) 位 ⇒ 指数**不变**（值不变） */
    const int32_t shift = prec - static_cast<int32_t>(ndigits);
    if (shift > 0) {
        XmBigIntRep view;
        view.sign = 1;
        view.nlimbs = XmI_BigRealWords(prec);
        view.limbs = rep->limbs;
        XmI_BigRealShiftLeft(&view, shift);
    }
    rep->exp2 = static_cast<int64_t>(exp);
    return XM_OK;
}

/// 把一个**精确**的 mpfr 值按模式舍入到目标精度，并判定「是否发生舍入」
/// @param[in]  exactVal  精确值（其精度 ≥ 目标精度时天然精确）
/// @param[in]  targetPrec 目标精度（位）
/// @param[in]  rnd       舍入模式（XM_RND_* 之一）
/// @param[out] out       结果（精度 = targetPrec）
/// @param[out] exact     未发生任何舍入
/// @note **精确性判据**（盒式头 R3）：`up`（向 +∞）与 `down`（向 -∞）都是
///       MPFR 的**正确舍入** ⇒ 两者相等 **当且仅当**精确值恰在目标网格上。
void RoundValue(mpfr_srcptr exactVal, mpfr_prec_t targetPrec, int32_t rnd, mpfr_ptr out,
                bool* exact)
{
    mpfr_t up;
    mpfr_t down;
    mpfr_init2(up, targetPrec);
    mpfr_init2(down, targetPrec);
    mpfr_set(up, exactVal, MPFR_RNDU);
    mpfr_set(down, exactVal, MPFR_RNDD);
    *exact = (mpfr_equal_p(up, down) != 0);
    switch (rnd) {
        case static_cast<int32_t>(XM_RND_NEAREST_EVEN):
            mpfr_set(out, exactVal, MPFR_RNDN);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_ZERO):
            mpfr_set(out, exactVal, MPFR_RNDZ);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_POS):
            mpfr_set(out, up, MPFR_RNDU);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_NEG):
            mpfr_set(out, down, MPFR_RNDD);
            break;
        default:
            /* 远离零：正取 up、负取 down（两次定向舍入的组合，盒式头 R4） */
            mpfr_set(out, (mpfr_sgn(up) > 0) ? up : down, MPFR_RNDN);
            break;
    }
    mpfr_clear(up);
    mpfr_clear(down);
}

/// 二元运算（按指定舍入模式执行 MPFR 的正确舍入运算）
void ApplyOp(XmI_MpfrOp op, mpfr_ptr out, mpfr_srcptr a, mpfr_srcptr b, mpfr_rnd_t rnd)
{
    switch (op) {
        case XM_I_MPFR_ADD:
            mpfr_add(out, a, b, rnd);
            break;
        case XM_I_MPFR_SUB:
            mpfr_sub(out, a, b, rnd);
            break;
        case XM_I_MPFR_MUL:
            mpfr_mul(out, a, b, rnd);
            break;
        default:
            mpfr_div(out, a, b, rnd);
            break;
    }
}

/// 由「结果 Rep + 是否精确」补齐误差界（**单次舍入**上界）
/// @note 上界 = `k·ulp_p(结果)`（k 由 `XmI_RoundFactor` 给出：就近 ½、定向 1）
///       ⇒ 是**可证上界**：MPFR 的结果与精确结果之差不超过半个 / 一个格距。
void FillBound(XmI_MpfrResult* out, int32_t prec, int32_t rnd)
{
    out->absBound = 0.0;
    if (out->exact) {
        return;
    }
    const double ulp = XmI_Pow2Int(out->rep.exp2 - static_cast<int64_t>(prec));
    out->absBound = XmI_RoundFactor(static_cast<XmRnd>(rnd)) * ulp;
}

} /* namespace */

XmStatus XmI_MpfrBinary(XmI_MpfrOp op, const XmBigRealRep* a, const XmBigRealRep* b,
                         int32_t prec, int32_t rnd, XmI_MpfrResult* out)
{
    if ((a == nullptr) || (b == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (prec < kXmIBigRealMinPrec) {
        return XM_BAD_PARAM;
    }
    if ((op == XM_I_MPFR_DIV) && (b->sign == 0)) {
        return XM_DOMAIN; /* 除数为零：值域外 */
    }
    const mpfr_prec_t p = static_cast<mpfr_prec_t>(prec);
    mpfr_t x;
    mpfr_t y;
    mpfr_t up;
    mpfr_t down;
    mpfr_t res;
    mpfr_init2(x, p);
    mpfr_init2(y, p);
    mpfr_init2(up, p);
    mpfr_init2(down, p);
    mpfr_init2(res, p);

    LoadRep(a, x);
    LoadRep(b, y);
    ApplyOp(op, up, x, y, MPFR_RNDU);
    ApplyOp(op, down, x, y, MPFR_RNDD);
    out->exact = (mpfr_equal_p(up, down) != 0);
    switch (rnd) {
        case static_cast<int32_t>(XM_RND_NEAREST_EVEN):
            ApplyOp(op, res, x, y, MPFR_RNDN);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_ZERO):
            ApplyOp(op, res, x, y, MPFR_RNDZ);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_POS):
            mpfr_set(res, up, MPFR_RNDU);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_NEG):
            mpfr_set(res, down, MPFR_RNDD);
            break;
        default:
            mpfr_set(res, (mpfr_sgn(up) > 0) ? up : down, MPFR_RNDN);
            break;
    }
    const XmStatus st = StoreRep(res, prec, static_cast<int8_t>(rnd), &out->rep);
    mpfr_clears(x, y, up, down, res, static_cast<mpfr_ptr>(nullptr));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    FillBound(out, prec, rnd);
    return XM_OK;
}

XmStatus XmI_MpfrReround(const XmBigRealRep* a, int32_t prec, int32_t rnd,
                          XmI_MpfrResult* out)
{
    if ((a == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (prec < kXmIBigRealMinPrec) {
        return XM_BAD_PARAM;
    }
    const mpfr_prec_t srcPrec = static_cast<mpfr_prec_t>(a->prec);
    mpfr_t x;
    mpfr_t res;
    mpfr_init2(x, srcPrec);
    mpfr_init2(res, static_cast<mpfr_prec_t>(prec));
    LoadRep(a, x);
    bool exact = false;
    RoundValue(x, static_cast<mpfr_prec_t>(prec), rnd, res, &exact);
    const XmStatus st = StoreRep(res, prec, static_cast<int8_t>(rnd), &out->rep);
    mpfr_clears(x, res, static_cast<mpfr_ptr>(nullptr));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->exact = exact;
    FillBound(out, prec, rnd);
    return XM_OK;
}

int32_t XmI_MpfrCmp(const XmBigRealRep* a, const XmBigRealRep* b)
{
    if ((a == nullptr) || (b == nullptr)) {
        return 0;
    }
    if (a->sign != b->sign) {
        return (a->sign > b->sign) ? 1 : -1;
    }
    if (a->sign == 0) {
        return 0;
    }
    const int32_t prec = (a->prec > b->prec) ? a->prec : b->prec;
    const mpfr_prec_t p = static_cast<mpfr_prec_t>(prec);
    mpfr_t x;
    mpfr_t y;
    mpfr_init2(x, p);
    mpfr_init2(y, p);
    LoadRep(a, x);
    LoadRep(b, y);
    const int c = mpfr_cmp(x, y); /* 精确比较（不引入舍入） */
    mpfr_clears(x, y, static_cast<mpfr_ptr>(nullptr));
    if (c == 0) {
        return 0;
    }
    const int32_t s = (c > 0) ? 1 : -1;
    return (a->sign < 0) ? -s : s;
}

XmStatus XmI_MpfrFromDouble(double x, int32_t prec, int32_t rnd, XmI_MpfrResult* out)
{
    if (out == nullptr) {
        return XM_BAD_PARAM;
    }
    if (prec < kXmIBigRealMinPrec) {
        return XM_BAD_PARAM;
    }
    mpfr_t v;
    mpfr_t res;
    mpfr_init2(v, 53);
    mpfr_init2(res, static_cast<mpfr_prec_t>(prec));
    /* double 的有效位 ≤ 53 ⇒ 在 53 位精度下**精确**（含次正规数：MPFR 的指数域
     * 远宽于 f64 ⇒ 次正规 double 被精确表示，无「次正规被抹平」的差异） */
    mpfr_set_d(v, x, MPFR_RNDN);
    bool exact = false;
    RoundValue(v, static_cast<mpfr_prec_t>(prec), rnd, res, &exact);
    const XmStatus st = StoreRep(res, prec, static_cast<int8_t>(rnd), &out->rep);
    mpfr_clears(v, res, static_cast<mpfr_ptr>(nullptr));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->exact = exact;
    FillBound(out, prec, rnd);
    return XM_OK;
}

XmStatus XmI_MpfrFromMag(const XmBigIntRep* mag, int64_t exp2, int32_t prec, int32_t rnd,
                          XmI_MpfrResult* out)
{
    if ((mag == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (prec < kXmIBigRealMinPrec) {
        return XM_BAD_PARAM;
    }
    const int32_t nbits = XmI_BigIntBitLength(mag);
    const mpfr_prec_t srcPrec =
        static_cast<mpfr_prec_t>((nbits > 2) ? nbits : 2);
    mpfr_t v;
    mpfr_t res;
    mpfr_init2(v, srcPrec);
    mpfr_init2(res, static_cast<mpfr_prec_t>(prec));
    LoadMag(mag, v);
    MulPow2(v, exp2);
    if (mag->sign < 0) {
        mpfr_neg(v, v, MPFR_RNDN);
    }
    bool exact = false;
    RoundValue(v, static_cast<mpfr_prec_t>(prec), rnd, res, &exact);
    const XmStatus st = StoreRep(res, prec, static_cast<int8_t>(rnd), &out->rep);
    mpfr_clears(v, res, static_cast<mpfr_ptr>(nullptr));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    out->exact = exact;
    FillBound(out, prec, rnd);
    return XM_OK;
}

XmStatus XmI_MpfrFromRatio(const XmBigIntRep* num, const XmBigIntRep* den, int32_t prec,
                            int32_t rnd, XmI_MpfrResult* out)
{
    if ((num == nullptr) || (den == nullptr) || (out == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (prec < kXmIBigRealMinPrec) {
        return XM_BAD_PARAM;
    }
    const int32_t nb = XmI_BigIntBitLength(num);
    const int32_t db = XmI_BigIntBitLength(den);
    if (db == 0) {
        return XM_DOMAIN; /* 分母为零：值域外 */
    }
    const int32_t wide = (nb > db) ? nb : db;
    const mpfr_prec_t srcPrec = static_cast<mpfr_prec_t>((wide > 2) ? wide : 2);
    const mpfr_prec_t p = static_cast<mpfr_prec_t>(prec);
    mpfr_t n;
    mpfr_t d;
    mpfr_t up;
    mpfr_t down;
    mpfr_t res;
    mpfr_init2(n, srcPrec);
    mpfr_init2(d, srcPrec);
    mpfr_init2(up, p);
    mpfr_init2(down, p);
    mpfr_init2(res, p);
    LoadMag(num, n);
    LoadMag(den, d);
    if (num->sign < 0) {
        mpfr_neg(n, n, MPFR_RNDN);
    }
    mpfr_div(up, n, d, MPFR_RNDU);
    mpfr_div(down, n, d, MPFR_RNDD);
    out->exact = (mpfr_equal_p(up, down) != 0);
    switch (rnd) {
        case static_cast<int32_t>(XM_RND_NEAREST_EVEN):
            mpfr_div(res, n, d, MPFR_RNDN);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_ZERO):
            mpfr_div(res, n, d, MPFR_RNDZ);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_POS):
            mpfr_set(res, up, MPFR_RNDU);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_NEG):
            mpfr_set(res, down, MPFR_RNDD);
            break;
        default:
            mpfr_set(res, (mpfr_sgn(up) > 0) ? up : down, MPFR_RNDN);
            break;
    }
    const XmStatus st = StoreRep(res, prec, static_cast<int8_t>(rnd), &out->rep);
    mpfr_clears(n, d, up, down, res, static_cast<mpfr_ptr>(nullptr));
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    FillBound(out, prec, rnd);
    return XM_OK;
}

XmStatus XmI_MpfrToIntMag(const XmBigRealRep* a, int64_t exp2, int32_t rnd,
                          XmBigIntRep* outMag, bool* exact)
{
    if ((a == nullptr) || (outMag == nullptr) || (exact == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 取整结果的位数上界：值的最高位指数 + 缩放（整数网格上的位数 ≤ 该指数） */
    const int64_t valueBits = static_cast<int64_t>(a->exp2) + exp2;
    if (valueBits > static_cast<int64_t>(kXmIBigIntMaxBits)) {
        return XM_UNSUPPORTED; /* 幅值超出整数的表示能力边界 */
    }
    /* ⚠ **结果精度必须够放下整个整数**：取整后的整数可能远宽于源精度 ⇒ 精度不足
     *   会让 `mpfr_rint` **丢掉低位**（静默截断）⇒ 精度取二者的较大者。 */
    int64_t resPrec = static_cast<int64_t>(a->prec);
    if (valueBits > resPrec) {
        resPrec = valueBits;
    }
    const mpfr_prec_t p = static_cast<mpfr_prec_t>(resPrec);
    mpfr_t x;
    mpfr_t res;
    mpfr_init2(x, static_cast<mpfr_prec_t>(a->prec));
    mpfr_init2(res, p);
    LoadRep(a, x);
    MulPow2(x, exp2);
    /* 取整到整数网格（间距 = 1） */
    switch (rnd) {
        case static_cast<int32_t>(XM_RND_NEAREST_EVEN):
            mpfr_rint(res, x, MPFR_RNDN);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_ZERO):
            mpfr_rint(res, x, MPFR_RNDZ);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_POS):
            mpfr_rint(res, x, MPFR_RNDU);
            break;
        case static_cast<int32_t>(XM_RND_TOWARD_NEG):
            mpfr_rint(res, x, MPFR_RNDD);
            break;
        default: {
            /* 远离零：正取向上、负取向下（两次取整的组合） */
            mpfr_t up;
            mpfr_t down;
            mpfr_init2(up, p);
            mpfr_init2(down, p);
            mpfr_rint(up, x, MPFR_RNDU);
            mpfr_rint(down, x, MPFR_RNDD);
            mpfr_set(res, (mpfr_sgn(x) > 0) ? up : down, MPFR_RNDN);
            mpfr_clear(up);
            mpfr_clear(down);
            break;
        }
    }
    /* 「原值本来就是整数」的判定：两次取整结果相同 ⇒ 原值在整数网格上 */
    *exact = (mpfr_equal_p(res, x) != 0);

    /* 导出整数幅值：结果是非负整数 ⇒ 有效位 ≤ 原值的有效位 + 1 */
    XmStatus st = XM_OK;
    if (mpfr_zero_p(res)) {
        *outMag = XmI_BigIntEmptyRep();
        mpfr_clears(x, res, static_cast<mpfr_ptr>(nullptr));
        return XM_OK;
    }
    /* 缓冲：n 位数字 + 可选负号 + 终止 NUL（同 `StoreRep` 的口径） */
    const size_t cap = static_cast<size_t>(p) + 4u;
    char* buf = nullptr;
    st = XmMem_Alloc(cap, reinterpret_cast<void**>(&buf));
    if (!XM_SUCCEEDED(st)) {
        mpfr_clears(x, res, static_cast<mpfr_ptr>(nullptr));
        return st;
    }
    mpfr_exp_t exp = 0;
    /* n 取 p（结果精度）⇒ 展开恰为 p 位（尾零补齐 ⇒ 无舍入） */
    const char* s = mpfr_get_str(buf, &exp, 2, static_cast<size_t>(p), res, MPFR_RNDN);
    if (s == nullptr) {
        XmMem_Free(buf);
        mpfr_clears(x, res, static_cast<mpfr_ptr>(nullptr));
        return XM_NUMERIC;
    }
    /* 取**幅值**：负号不计入数字位数（值 = 0.数字 × 2^exp，符号另行处理） */
    size_t idx = 0;
    if (s[0] == '-') {
        idx = 1;
    }
    const size_t ndigits = std::strlen(s + idx);
    if ((ndigits == 0u) || (ndigits > static_cast<size_t>(p))) {
        XmMem_Free(buf);
        mpfr_clears(x, res, static_cast<mpfr_ptr>(nullptr));
        return XM_NUMERIC;
    }
    /* 整数 ⇒ 位数 = exp（最高位为 1 ⇒ 值 ∈ [2^(exp−1), 2^exp)） */
    const int64_t totalBits = static_cast<int64_t>(exp);
    if ((totalBits <= 0) || (totalBits > static_cast<int64_t>(kXmIBigIntMaxBits))) {
        XmMem_Free(buf);
        mpfr_clears(x, res, static_cast<mpfr_ptr>(nullptr));
        return XM_UNSUPPORTED; /* 幅值超出整数的表示能力边界 */
    }
    /* 移位量：值 = D × 2^(exp − p)；若 exp < p 则末尾 (p − exp) 位必为零
     *   ⇒ 只取前 exp 位即整数的二进制展开（无需右移） */
    const int64_t shift = static_cast<int64_t>(exp) - static_cast<int64_t>(p);
    const size_t keep = (shift < 0) ? static_cast<size_t>(exp) : ndigits;
    const int32_t words = static_cast<int32_t>((totalBits + 63) / 64) + 1;
    st = XmI_BigIntAlloc(words, outMag);
    if (!XM_SUCCEEDED(st)) {
        XmMem_Free(buf);
        mpfr_clears(x, res, static_cast<mpfr_ptr>(nullptr));
        return st;
    }
    for (size_t k = 0; k < keep; ++k) {
        const char ch = s[idx + k];
        if (ch == '1') {
            const size_t bit = keep - 1u - k;
            outMag->limbs[bit / 64u] |= (1ULL << (bit % 64u));
        } else if (ch != '0') {
            XmMem_Free(buf);
            XmI_BigIntReset(outMag);
            mpfr_clears(x, res, static_cast<mpfr_ptr>(nullptr));
            return XM_NUMERIC;
        }
    }
    XmMem_Free(buf);
    if (shift > 0) {
        XmI_BigRealShiftLeft(outMag, static_cast<int32_t>(shift));
    }
    outMag->sign = 1;
    XmI_BigIntNormalize(outMag);
    mpfr_clears(x, res, static_cast<mpfr_ptr>(nullptr));
    return XM_OK;
}

#endif /* XM_HAVE_MPFR */

} /* namespace arith */
} /* namespace xm */
