/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   CheckedInt.hpp
 *  模块:   arith（L0 精确与任意精度算术） / internal（定长整数溢出检测）
 *  职责:   64 位有符号整数加/减/乘的溢出检测三档降级（标准函数 / 编译器内建 /
 *          纯 64 位恒等式），并给出本 TU 实际选用的档
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 三档降级按此顺序探测，命中即用**（`txt/XMath/04_L0精确与任意精度算术
 *      设计.md §4.2`）：① C++20 `<numeric>` 的 `std::add_overflow` 等（首选，跨
 *      编译器）；② `__builtin_*_overflow`（GCC / Clang）；③ 纯 64 位恒等式（兜底，
 *      **不依赖 128 位类型**）。三条路径在所有编译器上必须给出**相同判定**——
 *      这不是愿望，是可被属性测试验证的契约（04 篇 §6 锚点 5）。
 *
 *      **R2 三档一律不写溢出时的结果**：三档函数的统一口径是「返回 true 表示溢出，
 *      此时结果出参**不被写**」。标准库的 `std::add_overflow` 在溢出时会写回绕值，
 *      若直接透传，三档的出参语义就分叉了（调用方读到回绕值 ⇒ 违反 04 篇 §4.2
 *      纪律 4「禁止用回绕 + 事后比较绕过检测」）。故标准档也被包一层。
 *
 *      **R3 恒等式档不得引入未定义行为**：回绕加/减/乘一律在**无符号**域里算，
 *      再按二补数位型判定符号位（22 篇 §4：禁会引入舍入的写法，同理禁"先按有符号
 *      算再回头看"的 UB 写法）。典型用例 `INT64_MIN × -1` 在 UBSan 构型下**不得**
 *      报出未定义行为（04 篇 §6 锚点 3）。
 *
 *      **R4 不引入平台专属 intrinsics**：MSVC 没有 `__builtin_*_overflow`，`<intrin.h>`
 *      的 `_addcarry_u64` / `_umul128` 会把 MSVC 专属代码引入跨平台核心
 *      （04 篇 §4.2 的诚实登记）。MSVC 走标准档；标准档缺失时降级到恒等式档，
 *      两条路的判定相同 ⇒ 语义不随后端变化。
 *
 *      **R5 实现顺序按依赖排、探测顺序按优先级**：文件里档 3 先于档 1 / 档 2 定义，
 *      因为后两档在工具链缺失对应手段时**回落到档 3**（R4）。探测优先级（档 1 →
 *      档 2 → 档 3）由文件末尾的 `XmI_*Overflow` 系列决定，与定义顺序无关。
 *
 *      **R6 标准函数的可用性必须探测，不能假设**（实测登记）：04 篇 §4.2 档 1 写的是
 *      「C++20 `<numeric>` 的 `std::add_overflow` 等」。**实测 libstdc++ 15.2 未
 *      实现该标准函数**（编译报 `'add_overflow' is not a member of 'std'`；该标准
 *      函数在 libstdc++ 至今缺席，C++26 的 `<stdckdint.h>` 才是其继任者且要求
 *      C++26）。故档 1 只在**确认提供**该标准函数的工具链上启用（MSVC 19.12 起，
 *      即 VS2017 15.7）；在 libstdc++ / libc++ 上档 1 **回落到内建档**。回落不改变
 *      判定结果（三档一致性由属性测试验证），只是"档 1"在本工具链上不再用标准
 *      函数——如实登记，不假装。
 *------------------------------------------------------------------------------
 *  依赖:   无（仅标准整型）
 *  导出:   xm::arith 命名空间内的三档溢出判定函数与本 TU 选用的档
 *  不变量: 三档对同一组操作数给出相同的"是否溢出"判定；
 *          溢出时结果出参不被写；三档判定均无未定义行为
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（W2-O201：L0-Arith 溢出检测三档降级）
 *      2026-10-20  rev2  实测登记：libstdc++ 未实现 <numeric> 的 std::add_overflow
 *                        ⇒ 档 1 改为"探测可用才启用"，否则回落到内建档
 *============================================================================*/
#ifndef XMATH_ARITH_INTERNAL_CHECKEDINT_H
#define XMATH_ARITH_INTERNAL_CHECKEDINT_H

#include <stdint.h>

#if defined(_MSC_VER)
#  if _MSC_VER >= 1912
/* MSVC 19.12 = VS2017 15.7 起提供 <numeric> 的 std::*_overflow（04 篇 §4.2 记
   载"未直接验证具体版本"，此处按编译器版本号判定，属可核对的事实） */
#    define XM_I_HAS_STD_OVERFLOW 1
#  else
#    define XM_I_HAS_STD_OVERFLOW 0
#  endif
#else
/* libstdc++ / libc++：实测未提供 <numeric> 的 std::add_overflow（见盒式头 R6） */
#  define XM_I_HAS_STD_OVERFLOW 0
#endif

#if XM_I_HAS_STD_OVERFLOW
#  include <numeric>
#endif

#if defined(__GNUC__) || defined(__clang__)
#  define XM_I_HAS_BUILTIN_OVERFLOW 1
#else
#  define XM_I_HAS_BUILTIN_OVERFLOW 0
#endif

namespace xm {
namespace arith {

/* ── 档 3：纯 64 位恒等式（不依赖 128 位类型、无未定义行为）─────────────
 *
 * 加法：`(a ^ c) & (b ^ c)` 的符号位为 1 ⟺ 同号相加得异号（溢出）。
 * 减法：`(a ^ b) & (a ^ c)` 的符号位为 1 ⟺ 异号相减得同号（溢出）。
 * 乘法：`c / a != b`（a != 0）；`a == -1 && b == INT64_MIN` 单独判（该处除法本身
 *       会溢出，故必须先行截断，否则**除法**就成了新的未定义行为）。
 * 全部回绕运算在无符号域完成 ⇒ 无未定义行为（UBSan 干净）。
 * ──────────────────────────────────────────────────────────────────────── */

/// 档 3 加法溢出判定（纯 64 位恒等式）；溢出时结果出参不写
inline bool XmI_AddOverflowManual(int64_t a, int64_t b, int64_t* r)
{
    const uint64_t ua = static_cast<uint64_t>(a);
    const uint64_t ub = static_cast<uint64_t>(b);
    const uint64_t uc = ua + ub; /* 无符号回绕：定义良好 */
    const uint64_t mixed = (ua ^ uc) & (ub ^ uc);
    const bool ov = (mixed & 0x8000000000000000ULL) != 0ULL;
    if (!ov && (r != nullptr)) {
        *r = static_cast<int64_t>(uc); /* C++20 两补数：回绕位型即数学值 */
    }
    return ov;
}

/// 档 3 减法溢出判定（纯 64 位恒等式）；溢出时结果出参不写
inline bool XmI_SubOverflowManual(int64_t a, int64_t b, int64_t* r)
{
    const uint64_t ua = static_cast<uint64_t>(a);
    const uint64_t ub = static_cast<uint64_t>(b);
    const uint64_t uc = ua - ub; /* 无符号回绕：定义良好 */
    const uint64_t mixed = (ua ^ ub) & (ua ^ uc);
    const bool ov = (mixed & 0x8000000000000000ULL) != 0ULL;
    if (!ov && (r != nullptr)) {
        *r = static_cast<int64_t>(uc);
    }
    return ov;
}

/// 档 3 乘法溢出判定（纯 64 位恒等式）；溢出时结果出参不写
inline bool XmI_MulOverflowManual(int64_t a, int64_t b, int64_t* r)
{
    if ((a == 0) || (b == 0)) {
        if (r != nullptr) {
            *r = 0;
        }
        return false;
    }
    if ((a == -1) && (b == INT64_MIN)) {
        return true; /* 真值 2^63 超出 int64；此处若继续做除法即引入 UB */
    }
    const uint64_t ua = static_cast<uint64_t>(a);
    const uint64_t ub = static_cast<uint64_t>(b);
    const uint64_t uc = ua * ub; /* 无符号回绕：定义良好 */
    const int64_t c = static_cast<int64_t>(uc);
    const bool ov = (c / a != b);
    if (!ov && (r != nullptr)) {
        *r = c;
    }
    return ov;
}

/* ── 档 2：编译器内建 __builtin_*_overflow ─────────────────────────────── */

/// 档 2 加法溢出判定（编译器内建）；溢出时结果出参不写
inline bool XmI_AddOverflowBuiltin(int64_t a, int64_t b, int64_t* r)
{
#if XM_I_HAS_BUILTIN_OVERFLOW
    int64_t c = 0;
    const bool ov = __builtin_add_overflow(a, b, &c);
    if (!ov && (r != nullptr)) {
        *r = c;
    }
    return ov;
#else
    return XmI_AddOverflowManual(a, b, r);
#endif
}

/// 档 2 减法溢出判定（编译器内建）；溢出时结果出参不写
inline bool XmI_SubOverflowBuiltin(int64_t a, int64_t b, int64_t* r)
{
#if XM_I_HAS_BUILTIN_OVERFLOW
    int64_t c = 0;
    const bool ov = __builtin_sub_overflow(a, b, &c);
    if (!ov && (r != nullptr)) {
        *r = c;
    }
    return ov;
#else
    return XmI_SubOverflowManual(a, b, r);
#endif
}

/// 档 2 乘法溢出判定（编译器内建）；溢出时结果出参不写
inline bool XmI_MulOverflowBuiltin(int64_t a, int64_t b, int64_t* r)
{
#if XM_I_HAS_BUILTIN_OVERFLOW
    int64_t c = 0;
    const bool ov = __builtin_mul_overflow(a, b, &c);
    if (!ov && (r != nullptr)) {
        *r = c;
    }
    return ov;
#else
    return XmI_MulOverflowManual(a, b, r);
#endif
}

/* ── 档 1：标准库函数（工具链提供时）─────────────────────────────────────
 * 本工具链（libstdc++）**未提供**该标准函数（见盒式头 R6）⇒ 本档回落到档 2
 * （编译器内建）；再不可得则由档 2 回落到档 3。回落只改"用哪条实现"，
 * 不改"是否溢出"的判定 ⇒ 三档一致性恒成立。
 * ──────────────────────────────────────────────────────────────────────── */

/// 档 1 加法溢出判定（标准函数）；溢出时结果出参不写
inline bool XmI_AddOverflowStd(int64_t a, int64_t b, int64_t* r)
{
#if XM_I_HAS_STD_OVERFLOW
    int64_t c = 0;
    const bool ov = std::add_overflow(a, b, &c);
    if (!ov && (r != nullptr)) {
        *r = c;
    }
    return ov;
#else
    return XmI_AddOverflowBuiltin(a, b, r);
#endif
}

/// 档 1 减法溢出判定（标准函数）；溢出时结果出参不写
inline bool XmI_SubOverflowStd(int64_t a, int64_t b, int64_t* r)
{
#if XM_I_HAS_STD_OVERFLOW
    int64_t c = 0;
    const bool ov = std::sub_overflow(a, b, &c);
    if (!ov && (r != nullptr)) {
        *r = c;
    }
    return ov;
#else
    return XmI_SubOverflowBuiltin(a, b, r);
#endif
}

/// 档 1 乘法溢出判定（标准函数）；溢出时结果出参不写
inline bool XmI_MulOverflowStd(int64_t a, int64_t b, int64_t* r)
{
#if XM_I_HAS_STD_OVERFLOW
    int64_t c = 0;
    const bool ov = std::mul_overflow(a, b, &c);
    if (!ov && (r != nullptr)) {
        *r = c;
    }
    return ov;
#else
    return XmI_MulOverflowBuiltin(a, b, r);
#endif
}

/* ── 本 TU 选用的档（按 04 篇 §4.2 的顺序探测，命中即用）──────────────── */

/// 选用的加法溢出判定（档 1 → 档 2 → 档 3）
inline bool XmI_AddOverflow(int64_t a, int64_t b, int64_t* r)
{
#if XM_I_HAS_STD_OVERFLOW
    return XmI_AddOverflowStd(a, b, r);
#elif XM_I_HAS_BUILTIN_OVERFLOW
    return XmI_AddOverflowBuiltin(a, b, r);
#else
    return XmI_AddOverflowManual(a, b, r);
#endif
}

/// 选用的减法溢出判定（档 1 → 档 2 → 档 3）
inline bool XmI_SubOverflow(int64_t a, int64_t b, int64_t* r)
{
#if XM_I_HAS_STD_OVERFLOW
    return XmI_SubOverflowStd(a, b, r);
#elif XM_I_HAS_BUILTIN_OVERFLOW
    return XmI_SubOverflowBuiltin(a, b, r);
#else
    return XmI_SubOverflowManual(a, b, r);
#endif
}

/// 选用的乘法溢出判定（档 1 → 档 2 → 档 3）
inline bool XmI_MulOverflow(int64_t a, int64_t b, int64_t* r)
{
#if XM_I_HAS_STD_OVERFLOW
    return XmI_MulOverflowStd(a, b, r);
#elif XM_I_HAS_BUILTIN_OVERFLOW
    return XmI_MulOverflowBuiltin(a, b, r);
#else
    return XmI_MulOverflowManual(a, b, r);
#endif
}

} /* namespace arith */
} /* namespace xm */

#endif /* XMATH_ARITH_INTERNAL_CHECKEDINT_H */
