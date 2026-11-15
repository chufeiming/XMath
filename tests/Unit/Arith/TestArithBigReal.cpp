/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestArithBigReal.cpp
 *  模块:   tests/Unit/Arith（L0-Arith 契约与不变量）
 *  职责:   XmBigReal 的能力边界、降级语义、五种舍入模式与失败纪律的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 判据独立于被测实现**：舍入方向的判定用**精确有理数**（`XmRational`）
 *      作参照（1/3 的精确值），不用被测实现自己的浮点结果 ⇒ 判据不会被「同一个
 *      错误」同时污染（04 篇 §6 锚点 31 的纪律：判据必须自己校验）。
 *
 *      **R2 能力边界逐条对应 04 篇的验收锚点**：断言 10（prec ≥ 2）、断言 12
 *      （MPFR-OFF 下 SetPrec(64) 成功但实际 53 位）、断言 13（SetPrecExact 明确
 *      失败）、断言 14（MaxPrecision = 53）⇒ 04 篇正文出现的能力都有断言。
 *
 *      **R3 「失败不写出参」逐分支断言**：每个失败路径都用**字节级哨兵**
 *      （`0xA5A5A5A5A5A5A5A5`）验证出参未被覆盖。
 *
 *      **R4 五种舍入模式按「语义」而不是「结果互不相同」断言**：五种模式作用于
 *      同一个 p 位网格时，结果只可能是该值**两侧的相邻格点**（截断 / 上取），
 *      「就近」再取其中之一 ⇒ **结果最多只有两个不同值** ⇒ 「五种模式给出五个
 *      互不相同的值」在本层语义下**不可满足**。故本文件断言各模式的**方向性**
 *      （向零 ≤ 真值 ≤ 向 +∞ 等，用精确有理数判）与**并合关系**（正值上
 *      「向零 == 向 -∞」「远离零 == 向 +∞」），这才是真正区分五种语义的判据
 *      （偏差已如实登记，见交付报告）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Arith 公共头、Arith 内部头
 *  导出:   XmTest_ArithBigReal_Run
 *  不变量: 本套件全绿 ⇒ 能力边界、降级语义、舍入方向与失败纪律均符合 04 篇
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（W-L1：L0-Arith 多精度实数契约断言）
 *============================================================================*/

#include "XMath/Arith/BigReal.h"
#include "XMath/Arith/BigInt.h"
#include "XMath/Arith/Rational.h"
#include "XMath/Arith/Convert.h"

#include <bit>
#include <cstdint>
#include <cstring>

#include "Framework/Assert.h"
#include "Framework/Case.h"

#include "Arith/Internal/BigRealCore.hpp"
#include "Arith/Internal/Types.hpp"

namespace {

using xm::arith::XmBigRealRep;

/// 字节级哨兵（失败路径必须保持不变）
constexpr uint64_t kSentinel64 = 0xA5A5A5A5A5A5A5A5ULL;

/// 把一块内存**逐字节**填成哨兵模式（0xA5）
void FillSentinel(void* dst, size_t bytes)
{
    std::memset(dst, 0xA5, bytes);
}

/// 正无穷（位型组装；与库内实现同口径）
double PosInf()
{
    return std::bit_cast<double>(0x7FF0000000000000ULL);
}

/// 容差来源说明（框架强制：tolSrc 缺失即判失败）
constexpr const char* kTolExact =
    "判据：两值均为二进制精确值（p ≤ 53 的 dyadic 值）⇒ 期望逐位相同 ⇒ 容差 0";

} /* namespace */

int XmTest_ArithBigReal_Run(void)
{
    xmt::Case c;

    /* ── 锚点 10：prec 恒 ≥ 2，SetPrec 不接受 prec < 2 ──────────────────── */
    {
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建 53 位实数");
        int32_t prec = -1;
        c.Status(XmBigReal_GetPrec(v, &prec), XM_OK, "查询初始精度");
        c.Check(prec == 53, "初始精度 = 53");

        c.Status(XmBigReal_SetPrec(v, 1, XM_RND_NEAREST_EVEN), XM_BAD_PARAM,
                 "SetPrec(prec=1) 判坏参数（04 篇 锚点 10）");
        int32_t after = -1;
        c.Status(XmBigReal_GetPrec(v, &after), XM_OK, "失败后复查精度");
        c.Check(after == 53, "SetPrec 失败后精度不变（失败不写出参）");
        int32_t rndAfter = -1;
        c.Status(XmBigReal_GetRnd(v, &rndAfter), XM_OK, "失败后复查模式");
        c.Check(rndAfter == static_cast<int32_t>(XM_RND_NEAREST_EVEN), "SetPrec 失败后模式不变");

        c.Status(XmBigReal_SetPrec(v, 0, XM_RND_NEAREST_EVEN), XM_BAD_PARAM,
                 "SetPrec(prec=0) 判坏参数");
        c.Status(XmBigReal_SetPrec(v, -7, XM_RND_NEAREST_EVEN), XM_BAD_PARAM,
                 "SetPrec(prec<0) 判坏参数");
        c.Status(XmBigReal_SetPrec(nullptr, 53, XM_RND_NEAREST_EVEN), XM_BAD_PARAM,
                 "SetPrec(空句柄) 判坏参数");
        /* NOTE: 越界枚举值走**运行期变量**——常量越界的 enum 转换在 -Wconversion
         * 下是未定义行为（既有惯例见 tests/Unit/Base/TestNegPath.cpp）。 */
        int32_t rawRnd = 99;
        c.Status(XmBigReal_SetPrec(v, 53, static_cast<XmRnd>(rawRnd)), XM_BAD_PARAM,
                 "SetPrec(非法模式) 判坏参数");

        /* Rep 的不变量：prec ≥ 2（白盒断言，04 篇 §6 锚点 10） */
        const XmBigRealRep* rep = &static_cast<XmBigRealOpaque*>(v)->rep;
        c.Check(rep->prec >= 2, "Rep 的 prec ≥ 2（04 篇 §2.1）");
        XmBigReal_Release(v);
    }

    /* ── 锚点 12 / 14：降级可预知（MPFR-OFF ⇒ 实际精度 53）─────────────── */
    {
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        c.Status(XmBigReal_SetPrec(v, 64, XM_RND_NEAREST_EVEN), XM_OK,
                 "SetPrec(64) 调用成功（04 篇 锚点 12：降级构型退到上限 / MPFR 构型给真 64 位）");
        int32_t prec = -1;
        c.Status(XmBigReal_GetPrec(v, &prec), XM_OK, "查询降级后的实际精度");
#if XM_HAVE_MPFR
        c.Check(prec == 64, "MPFR 构型：实际精度 = 64（**真多精度**，不降级）");
#else
        c.Check(prec == 53, "降级后的实际精度 = 53（不是 64）");
#endif
        int32_t maxPrec = -1;
        c.Status(XmBigReal_MaxPrecision(&maxPrec), XM_OK, "查询能力上限");
#if XM_HAVE_MPFR
        c.Check(maxPrec == 65536, "MaxPrecision = 65536（MPFR 构型）");
#else
        c.Check(maxPrec == 53, "MaxPrecision = 53（MPFR-OFF 构型）");
#endif
        c.Check(maxPrec == xm::arith::kXmIBigRealMaxPrec, "能力上限 = 内部常量");

        /* 锚点 13：显式失败变体（**能否达到**由构型决定 ⇒ 断言按构型分档） */
#if XM_HAVE_MPFR
        c.Status(XmBigReal_SetPrecExact(v, 64, XM_RND_NEAREST_EVEN), XM_OK,
                 "SetPrecExact(64) 成功（MPFR 构型：能力边界内）");
        c.Status(XmBigReal_GetPrec(v, &prec), XM_OK, "成功后复查精度");
        c.Check(prec == 64, "SetPrecExact(64) 后精度 = 64（真多精度已生效）");
#else
        c.Status(XmBigReal_SetPrecExact(v, 64, XM_RND_NEAREST_EVEN), XM_UNSUPPORTED,
                 "SetPrecExact(64) 判不支持（04 篇 锚点 13）");
        c.Status(XmBigReal_GetPrec(v, &prec), XM_OK, "失败后复查精度");
        c.Check(prec == 53, "SetPrecExact 失败后值不变（失败不写）");
#endif
        c.Status(XmBigReal_SetPrecExact(v, 40, XM_RND_NEAREST_EVEN), XM_OK,
                 "SetPrecExact(40) 成功（能力边界内）");
        c.Status(XmBigReal_GetPrec(v, &prec), XM_OK, "查询精确设置后的精度");
        c.Check(prec == 40, "SetPrecExact(40) 后精度 = 40");
        c.Status(XmBigReal_SetPrecExact(v, 1, XM_RND_NEAREST_EVEN), XM_BAD_PARAM,
                 "SetPrecExact(prec<2) 判坏参数");
        XmBigReal_Release(v);
    }

    /* ── 最小精度（prec = 2）与零值 ─────────────────────────────────────── */
    {
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(2, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建 2 位实数（最小精度）");
        int32_t prec = -1;
        c.Status(XmBigReal_GetPrec(v, &prec), XM_OK, "查询最小精度");
        c.Check(prec == 2, "最小精度 = 2");
        int32_t sign = 9;
        c.Status(XmBigReal_Sign(v, &sign), XM_OK, "查询零的符号");
        c.Check(sign == 0, "零的符号 = 0（不存在 -0）");
        int32_t isZero = 9;
        c.Status(XmBigReal_IsZero(v, &isZero), XM_OK, "查询零判定");
        c.Check(isZero == 1, "零的判定 = 1");
        c.Status(XmBigReal_New(1, XM_RND_NEAREST_EVEN, &v), XM_BAD_PARAM,
                 "New(prec=1) 判坏参数（prec ≥ 2 的不变量）");
        XmBigReal_Release(v);
    }

    /* ── 舍入模式：五种语义的方向性（判据 = 精确有理数 1/3）────────────── */
    {
        XmRational third = nullptr;
        c.Status(XmRational_FromInts(1, 3, &third), XM_OK, "构造精确的 1/3");

        /* p = 2 ⇒ 1/3 落在两个格点之间（0.25 与 0.375）⇒ 五种模式给出**两个**值 */
        const XmRnd modes[5] = {XM_RND_NEAREST_EVEN, XM_RND_TOWARD_ZERO, XM_RND_TOWARD_POS,
                                XM_RND_TOWARD_NEG, XM_RND_AWAY_FROM_ZERO};
        double got[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
        for (int i = 0; i < 5; ++i) {
            XmBigReal q = nullptr;
            c.Status(XmBigReal_New(2, modes[i], &q), XM_OK, "按模式新建实数");
            XmErrBound err = {0.0, 0.0};
            c.Status(XmBigReal_SetFromRational(q, third, modes[i], &err), XM_OK,
                     "按模式转换 1/3");
            c.Status(XmBigReal_ToDouble(q, modes[i], &got[i], &err), XM_OK, "按模式的结果转 double");
            XmBigReal_Release(q);
        }
        c.Near("向零截断 = 0.25", got[1], 0.25, 0.0, kTolExact);
        c.Near("向 -∞ = 0.25（正值上与向零同值）", got[3], 0.25, 0.0, kTolExact);
        c.Near("向 +∞ = 0.375", got[2], 0.375, 0.0, kTolExact);
        c.Near("远离零 = 0.375（正值上与向 +∞ 同值）", got[4], 0.375, 0.0, kTolExact);
        c.Near("就近取偶 = 0.375（1/3 的二进制展开 0.0101…b ⇒ 进位）", got[0], 0.375, 0.0,
               kTolExact);

        /* 方向性的精确判据：向零 < 1/3 < 向 +∞（用精确有理数比较，不用浮点） */
        XmBigReal qzero = nullptr;
        XmBigReal qinf = nullptr;
        XmRational qa = nullptr;
        XmRational qb = nullptr;
        c.Status(XmBigReal_New(2, XM_RND_TOWARD_ZERO, &qzero), XM_OK, "新建向零的容器");
        c.Status(XmBigReal_New(2, XM_RND_TOWARD_POS, &qinf), XM_OK, "新建向 +∞ 的容器");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromRational(qzero, third, XM_RND_TOWARD_ZERO, &err), XM_OK,
                 "向零的 1/3");
        c.Status(XmBigReal_SetFromRational(qinf, third, XM_RND_TOWARD_POS, &err), XM_OK,
                 "向 +∞ 的 1/3");
        c.Status(XmBigReal_ToRational(qzero, XM_RND_NEAREST_EVEN, &qa, &err), XM_OK,
                 "向零结果转有理数");
        c.Status(XmBigReal_ToRational(qinf, XM_RND_NEAREST_EVEN, &qb, &err), XM_OK,
                 "向 +∞ 结果转有理数");
        int32_t cmp = 0;
        c.Status(XmRational_Cmp(qa, third, &cmp), XM_OK, "比较向零结果与 1/3");
        c.Check(cmp < 0, "向零截断的 1/3 **小于** 真值（精确有理数判据）");
        c.Status(XmRational_Cmp(qb, third, &cmp), XM_OK, "比较向 +∞ 结果与 1/3");
        c.Check(cmp > 0, "向 +∞ 的 1/3 **大于** 真值（精确有理数判据）");
        XmRational_Release(qb);
        XmRational_Release(qa);
        XmBigReal_Release(qinf);
        XmBigReal_Release(qzero);
        XmRational_Release(third);
    }

    /* ── 负值的定向语义（镜像）─────────────────────────────────────────── */
    {
        XmRational negThird = nullptr;
        c.Status(XmRational_FromInts(-1, 3, &negThird), XM_OK, "构造精确的 -1/3");
        XmBigReal q = nullptr;
        c.Status(XmBigReal_New(2, XM_RND_TOWARD_ZERO, &q), XM_OK, "新建容器");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromRational(q, negThird, XM_RND_TOWARD_ZERO, &err), XM_OK,
                 "向零的 -1/3");
        double d = 0.0;
        c.Status(XmBigReal_ToDouble(q, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "转 double");
        c.Near("负值上向零截断的 -1/3 = -0.25", d, -0.25, 0.0, kTolExact);
        XmRational qr = nullptr;
        c.Status(XmBigReal_ToRational(q, XM_RND_NEAREST_EVEN, &qr, &err), XM_OK, "转有理数");
        int32_t cmp = 0;
        c.Status(XmRational_Cmp(qr, negThird, &cmp), XM_OK, "比较向零结果与 -1/3");
        c.Check(cmp > 0, "负值上向零截断的 -1/3 **大于** 真值（精确有理数判据）");
        XmRational_Release(qr);
        XmBigReal_Release(q);
        XmRational_Release(negThird);
    }

    /* ── 可判定性：整数 → 足够大精度的实数 ⇒ 逐位精确（err = {0,0}）────── */
    {
        XmBigInt bi = nullptr;
        c.Status(XmBigInt_FromStr("1099511627777", 10, &bi), XM_OK, "构造 2^40+1");
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建 53 位实数");
        XmErrBound err;
        err.abs = 1.0;
        err.rel = 1.0;
        c.Status(XmBigReal_SetFromBigInt(v, bi, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "整数 → 实数（53 位足够）");
        c.Near("无舍入时误差界的 abs 分量 = 0", err.abs, 0.0, 0.0, kTolExact);
        c.Near("无舍入时误差界的 rel 分量 = 0", err.rel, 0.0, 0.0, kTolExact);
        double d = 0.0;
        c.Status(XmBigReal_ToDouble(v, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "实数转 double");
        c.Near("2^40+1 逐位精确", d, 1099511627777.0, 0.0, kTolExact);
        XmBigReal_Release(v);
        XmBigInt_Release(bi);
    }

        /* ── 舍入发生时误差界为「有限界」（M2 三档的第二档）────────────────── */
    {
        XmRational third = nullptr;
        c.Status(XmRational_FromInts(1, 3, &third), XM_OK, "构造 1/3");
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建 53 位实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromRational(v, third, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "1/3 → 53 位实数（发生舍入）");
        /* M2 三档整改后：第二档 = **有限绝对界**（不再是 {+inf,+inf}）。
         *   界 = 长除法的余数残差 `2^帧LSB`（= 2^-55）＋ 末步舍入 `½·ulp_p`
         *   （ulp_p = 2^(exp2−prec) = 2^-54）= 2^-55 + 2^-55 = **2^-54**。 */
#if XM_HAVE_MPFR
        /* MPFR 构型：MPFR 对**精确操作数**做正确舍入 ⇒ **没有**回退路径那条
         *   「对齐截断残差」（04 篇 §7.5）⇒ 误差界只剩「末步舍入」一项：
         *   ½·ulp_p = ½·2^(exp2−prec) = ½·2^-54 = **2^-55**（比回退路径紧一倍）。 */
        c.Ulp("发生舍入时误差界的 abs 分量 = 2^-55（MPFR 正确舍入：只剩末步 ½·2^-54）", err.abs,
              0x1p-55, 0.0);
#else
        c.Ulp("发生舍入时误差界的 abs 分量 = 2^-54（残差 2^-55 ＋ 末步 ½·2^-54）", err.abs,
              0x1p-54, 0.0);
#endif
        c.Ulp("发生舍入时误差界的 rel 分量 = 0（本层给的是绝对界）", err.rel, 0.0, 0.0);
        /* 判据独立于被测实现：真值 1/3 与 53 位网格点 `6004799503160661·2^-53` 的
         *   差，用 **long double**（64 位尾数 ⇒ 参照自身的相对误差 ≤ 2^-64，比被测
         *   路径的 2^-54 小 10 个数量级）算出 ⇒ 不复用被测路径的结果。 */
        const long double truth = 1.0L / 3.0L;
        const long double got = 6004799503160661.0L / 9007199254740992.0L;
        c.Check((truth - got) <= static_cast<long double>(err.abs),
                "有限界覆盖真误差（1/3 的 53 位舍入误差 ≤ 界）");
        XmBigReal_Release(v);
        XmRational_Release(third);
    }

    /* ── 算术：加减乘除 + 除零 + 失败不写出参 ───────────────────────────── */
    {
        XmBigReal one = nullptr;
        XmBigReal two = nullptr;
        /* NOTE: 误差界出参**必填**（03 篇 §8 范式 1 第 2 条，M1）⇒ 本块的所有
         *   带 `err` 的入口都共用这一个局部出参；声明放在**首次使用之前**。 */
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &one), XM_OK, "新建实数");
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &two), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromDouble(one, 1.0, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "one := 1.0");
        c.Status(XmBigReal_SetFromDouble(two, 2.0, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "two := 2.0");

        XmBigReal sum = nullptr;
        err.abs = -1.0;
        err.rel = -1.0;
        c.Status(XmBigReal_Add(one, two, XM_RND_NEAREST_EVEN, &sum, &err), XM_OK, "1.0 + 2.0");
        c.Near("1.0 + 2.0 无舍入 ⇒ 误差界 abs = 0", err.abs, 0.0, 0.0, kTolExact);
        double d = 0.0;
        c.Status(XmBigReal_ToDouble(sum, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "和转 double");
        c.Near("1.0 + 2.0 = 3.0", d, 3.0, 0.0, kTolExact);

        XmBigReal diff = nullptr;
        c.Status(XmBigReal_Sub(two, one, XM_RND_NEAREST_EVEN, &diff, &err), XM_OK, "2.0 - 1.0");
        c.Status(XmBigReal_ToDouble(diff, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "差转 double");
        c.Near("2.0 - 1.0 = 1.0", d, 1.0, 0.0, kTolExact);

        XmBigReal prod = nullptr;
        c.Status(XmBigReal_Mul(two, two, XM_RND_NEAREST_EVEN, &prod, &err), XM_OK, "2.0 × 2.0");
        c.Status(XmBigReal_ToDouble(prod, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "积转 double");
        c.Near("2.0 × 2.0 = 4.0", d, 4.0, 0.0, kTolExact);

        XmBigReal quot = nullptr;
        c.Status(XmBigReal_Div(one, two, XM_RND_NEAREST_EVEN, &quot, &err), XM_OK, "1.0 / 2.0");
        c.Status(XmBigReal_ToDouble(quot, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "商转 double");
        c.Near("1.0 / 2.0 = 0.5", d, 0.5, 0.0, kTolExact);

        /* 除零：值域外，且出参保持哨兵 */
        XmBigReal zero = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &zero), XM_OK, "新建零实数");
        XmBigReal sentinelOut = reinterpret_cast<XmBigReal>(kSentinel64);
        c.Status(XmBigReal_Div(one, zero, XM_RND_NEAREST_EVEN, &sentinelOut, &err), XM_DOMAIN,
                 "除以零判值域外（XM_DOMAIN）");
        c.Check(reinterpret_cast<uintptr_t>(sentinelOut) == kSentinel64,
                "除零失败后出参保持哨兵（失败不写出参）");
        c.Near("除零失败后 err 的 abs 分量未被写", err.abs, 0.0, 0.0, kTolExact);

        /* 空指针与非法模式路径 */
        c.Status(XmBigReal_Add(nullptr, two, XM_RND_NEAREST_EVEN, &sum, &err), XM_BAD_PARAM,
                 "Add(空操作数) 判坏参数");
        c.Status(XmBigReal_Add(one, two, XM_RND_NEAREST_EVEN, nullptr, &err), XM_BAD_PARAM,
                 "Add(空出参) 判坏参数");
        /* NOTE: 越界枚举值走运行期变量（见上方 SetPrec 处的同类说明）。 */
        int32_t rawRnd = 42;
        c.Status(XmBigReal_Add(one, two, static_cast<XmRnd>(rawRnd), &sum, &err), XM_BAD_PARAM,
                 "Add(非法模式) 判坏参数");
        c.Near("Add 失败后 err 的 abs 分量未被写", err.abs, 0.0, 0.0, kTolExact);

        /* 复制 */
        XmBigReal copy = nullptr;
        c.Status(XmBigReal_Copy(one, &copy), XM_OK, "复制实数");
        double dc = 0.0;
        c.Status(XmBigReal_ToDouble(copy, XM_RND_NEAREST_EVEN, &dc, &err), XM_OK, "副本转 double");
        c.Near("副本的值 = 1.0", dc, 1.0, 0.0, kTolExact);

        /* 取相反数 / 绝对值 */
        XmBigReal neg = nullptr;
        c.Status(XmBigReal_Neg(one, &neg), XM_OK, "取相反数");
        c.Status(XmBigReal_ToDouble(neg, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "相反数转 double");
        c.Near("-1.0 的相反数 = -1.0", d, -1.0, 0.0, kTolExact);
        XmBigReal absv = nullptr;
        c.Status(XmBigReal_Abs(neg, &absv), XM_OK, "取绝对值");
        c.Status(XmBigReal_ToDouble(absv, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "绝对值转 double");
        c.Near("|-1.0| = 1.0", d, 1.0, 0.0, kTolExact);

        /* 零的相反数仍是零（不存在 -0） */
        XmBigReal negZero = nullptr;
        c.Status(XmBigReal_Neg(zero, &negZero), XM_OK, "零取相反数");
        int32_t zsign = 9;
        c.Status(XmBigReal_Sign(negZero, &zsign), XM_OK, "查询 -0 的符号");
        c.Check(zsign == 0, "零的相反数的符号仍为 0（不存在 -0）");

        /* 比较 */
        int32_t cmp = 0;
        c.Status(XmBigReal_Cmp(one, two, &cmp), XM_OK, "比较 1.0 与 2.0");
        c.Check(cmp < 0, "1.0 < 2.0");
        c.Status(XmBigReal_Cmp(two, one, &cmp), XM_OK, "比较 2.0 与 1.0");
        c.Check(cmp > 0, "2.0 > 1.0");
        c.Status(XmBigReal_Cmp(one, one, &cmp), XM_OK, "比较 1.0 与 1.0");
        c.Check(cmp == 0, "1.0 == 1.0");

        XmBigReal_Release(negZero);
        XmBigReal_Release(absv);
        XmBigReal_Release(neg);
        XmBigReal_Release(copy);
        XmBigReal_Release(quot);
        XmBigReal_Release(prod);
        XmBigReal_Release(diff);
        XmBigReal_Release(sum);
        XmBigReal_Release(zero);
        XmBigReal_Release(two);
        XmBigReal_Release(one);
    }

    /* ── 跨 64 位边界的移位与大整数的往返（尾数/高位提取的判定）────────── */
    {
        XmBigInt base = nullptr;
        /* NOTE: 误差界出参**必填**（M1）⇒ 声明放在**首次使用之前**。 */
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigInt_FromI64(2, &base), XM_OK, "构造 2");
        XmBigInt pow100 = nullptr;
        c.Status(XmBigInt_Pow(base, 100, &pow100), XM_OK, "构造 2^100");
        XmBigInt pow130 = nullptr;
        c.Status(XmBigInt_Pow(base, 130, &pow130), XM_OK, "构造 2^130");
        XmBigInt pow300 = nullptr;
        c.Status(XmBigInt_Pow(base, 300, &pow300), XM_OK, "构造 2^300（超过帧缓冲的 256 位）");

        /* ① 2^130：舍入时的移位跨 64 位字边界 ⇒ 往返必须逐位一致 */
        XmBigReal r130 = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &r130), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromBigInt(r130, pow130, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "2^130 → 实数（移位跨 64 位字边界）");
        XmBigInt back130 = nullptr;
        c.Status(XmBigReal_ToBigInt(r130, XM_RND_TOWARD_ZERO, &back130, &err), XM_OK,
                 "实数 → 整数");
        int32_t cmp = 0;
        c.Status(XmBigInt_Cmp(back130, pow130, &cmp), XM_OK, "比较往返结果");
        c.Check(cmp == 0, "2^130 往返一致（移位跨 64 位字边界）");
        XmBigInt_Release(back130);
        XmBigReal_Release(r130);

        /* ② 2^300：尾数超过帧缓冲字数 ⇒ 高位必须被正确取出（否则值被截断） */
        XmBigReal r300 = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &r300), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromBigInt(r300, pow300, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "2^300 → 实数（尾数超过帧缓冲字数）");
        XmBigInt back300 = nullptr;
        c.Status(XmBigReal_ToBigInt(r300, XM_RND_TOWARD_ZERO, &back300, &err), XM_OK,
                 "实数 → 整数");
        c.Status(XmBigInt_Cmp(back300, pow300, &cmp), XM_OK, "比较往返结果");
        c.Check(cmp == 0, "2^300 往返一致（高位提取正确）");
        XmBigInt_Release(back300);
        XmBigReal_Release(r300);

        /* ③ 指数差 > 64 位的加法：1.0 + 2^-100 ⇒ 值 = 1.0，但**发生了截断** */
        XmBigReal one = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &one), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromDouble(one, 1.0, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "one := 1.0");
        XmBigReal p100 = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &p100), XM_OK, "新建实数");
        c.Status(XmBigReal_SetFromBigInt(p100, pow100, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "2^100 → 实数");
        XmBigReal inv = nullptr;
        c.Status(XmBigReal_Div(one, p100, XM_RND_NEAREST_EVEN, &inv, &err), XM_OK,
                 "1 / 2^100");
        XmBigReal sum = nullptr;
        err.abs = 0.0;
        err.rel = 0.0;
        c.Status(XmBigReal_Add(one, inv, XM_RND_NEAREST_EVEN, &sum, &err), XM_OK, "1.0 + 2^-100");
        /* M2 三档整改后：**发生舍入** ⇒ 第二档（**有限绝对界**），不再是 {+inf,+inf}。
         *   界 = 对齐残差 `2^帧LSB` ＋ 末步舍入 `½·ulp_p(结果)`。
         *   ⚠ 判据必须在**下一次调用覆写 err 之前**读取（`err` 是共用出参）。 */
        c.Check(err.abs > 0.0 && err.abs < PosInf(),
                "发生截断时误差界是**有限界**（第二档；不再是 +inf）");
        c.Ulp("有限界的 rel 分量 = 0（本层给的是绝对界）", err.rel, 0.0, 0.0);
        /* 判据**独立于被测实现**：真值 = 1 + 2^-100、结果 = 1.0 ⇒ 真误差 = 2^-100
         *   （由 1 + 2^-100 的精确值与结果相减得出 ⇒ 不复用被测路径算误差）。 */
        c.Check(err.abs >= 0x1p-100, "有限界覆盖真误差（真误差 = 2^-100）");
        c.Check(err.abs <= 0x1p-52, "有限界不过度松弛（≤ 末步舍入项的量级 2^-52）");
        double d = 0.0;
        c.Status(XmBigReal_ToDouble(sum, XM_RND_NEAREST_EVEN, &d, &err), XM_OK, "和转 double");
        c.Near("1.0 + 2^-100 = 1.0（低位被截断）", d, 1.0, 0.0, kTolExact);
        XmBigReal_Release(sum);
        XmBigReal_Release(inv);
        XmBigReal_Release(p100);
        XmBigReal_Release(one);
        XmBigInt_Release(pow300);
        XmBigInt_Release(pow130);
        XmBigInt_Release(pow100);
        XmBigInt_Release(base);
    }

    /* ── 十进制文本化（精确展开）────────────────────────────────────────── */
    {
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(v, 1.5, XM_RND_NEAREST_EVEN, &err), XM_OK,
                 "v := 1.5");
        size_t len = 0;
        c.Status(XmBigReal_ToStr(v, nullptr, 0, &len), XM_OK, "查询十进制长度");
        c.Check(len == 3, "1.5 的十进制长度 = 3（\"1.5\"）");
        char buf[32];
        c.Status(XmBigReal_ToStr(v, buf, sizeof buf, &len), XM_OK, "文本化 1.5");
        c.Check(len == 3, "填充后的长度 = 3");
        c.Check(buf[0] == '1' && buf[1] == '.' && buf[2] == '5', "1.5 的十进制文本 = \"1.5\"");

        /* 容量不足 ⇒ XM_OVERFLOW 且写入需求长度 */
        size_t need = 0;
        char small[2];
        c.Status(XmBigReal_ToStr(v, small, sizeof small, &need), XM_OVERFLOW, "容量不足判溢出");
        c.Check(need == 3, "XM_OVERFLOW 写入需求长度 = 3");

        /* 零 ⇒ "0" */
        XmBigReal z = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &z), XM_OK, "新建零实数");
        c.Status(XmBigReal_ToStr(z, buf, sizeof buf, &len), XM_OK, "文本化零");
        c.Check(len == 1 && buf[0] == '0', "零的十进制文本 = \"0\"");
        c.Status(XmBigReal_ToStr(nullptr, buf, sizeof buf, &len), XM_BAD_PARAM,
                 "ToStr(空句柄) 判坏参数");
        XmBigReal_Release(z);
        XmBigReal_Release(v);

        /* 小数值：**前导零必须补齐**（小数点位置由分母的 2 的幂决定） */
        {
            XmBigReal tiny = nullptr;
            c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &tiny), XM_OK, "新建实数");
            c.Status(XmBigReal_SetFromDouble(tiny, 5.0e-324, XM_RND_NEAREST_EVEN, &err), XM_OK,
                     "tiny := 5e-324（= 2^-1074）");
            size_t tlen = 0;
            c.Status(XmBigReal_ToStr(tiny, nullptr, 0, &tlen), XM_OK, "查询十进制长度");
            /* 值 = 5^1074 / 10^1074 ⇒ 精确展开**恰有 1074 位小数**（分子为奇数 ⇒ 不可约） */
            c.Check(tlen == 1076, "2^-1074 的十进制展开长度 = 1076（\"0.\" + 1074 位小数）");
            char tinyBuf[1077];
            c.Status(XmBigReal_ToStr(tiny, tinyBuf, sizeof tinyBuf, &len), XM_OK, "文本化极小值");
            c.Check(len == 1076, "填充后的长度 = 1076");
            c.Check(tinyBuf[0] == '0' && tinyBuf[1] == '.', "极小值的文本以 \"0.\" 开头");
            c.Check(tinyBuf[2] == '0' && tinyBuf[324] == '0' && tinyBuf[325] == '4',
                    "极小值的前导零已补齐（text[2..324] 全为 0，首个非零位在 text[325]）");
            XmBigReal_Release(tiny);
        }
    }

    /* ── M1/M2/M3 的误差界契约：必填 + 三档 + 失败**逐字节未变** ─────────── */
    {
        XmBigReal one = nullptr;
        XmBigReal two = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &one), XM_OK, "新建实数");
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &two), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(one, 1.0, XM_RND_NEAREST_EVEN, &err), XM_OK, "one := 1.0");
        c.Status(XmBigReal_SetFromDouble(two, 2.0, XM_RND_NEAREST_EVEN, &err), XM_OK, "two := 2.0");

        /* ① 四个算术入口：成功 ⇒ err **被写**；失败 ⇒ err **逐字节未变**；
         *    err == NULL ⇒ XM_BAD_PARAM 且其它出参**逐字节未变**（M1 的锚点）。 */
        using ArithFn = XmStatus (*)(const XmBigReal, const XmBigReal, XmRnd, XmBigReal*,
                                     XmErrBound*);
        const ArithFn arithFns[4] = {XmBigReal_Add, XmBigReal_Sub, XmBigReal_Mul, XmBigReal_Div};
        const char* const arithNames[4] = {"Add", "Sub", "Mul", "Div"};
        char msg[160];
        for (int i = 0; i < 4; ++i) {
            /* 成功 ⇒ err 被写（1.0 与 2.0 的加减乘除都无舍入 ⇒ 第一档 {0,0}） */
            XmBigReal r = nullptr;
            XmErrBound e = {0.0, 0.0};
            c.Status(arithFns[i](one, two, XM_RND_NEAREST_EVEN, &r, &e), XM_OK,
                     "算术入口成功");
            std::snprintf(msg, sizeof msg, "%s 成功 ⇒ err 被写且落在「精确」档（{0,0}）",
                          arithNames[i]);
            c.Check((e.abs == 0.0) && (e.rel == 0.0), msg);
            XmBigReal_Release(r);

            /* 失败（非法模式）⇒ err 逐字节未变 */
            XmErrBound guard;
            FillSentinel(&guard, sizeof guard);
            XmErrBound guardBefore = guard;
            XmBigReal out2 = nullptr;
            int32_t rawRnd = 99; /* 越界枚举走运行期变量（-Wconversion 下常量越界是 UB） */
            c.Status(arithFns[i](one, two, static_cast<XmRnd>(rawRnd), &out2, &guard),
                     XM_BAD_PARAM, "非法模式 ⇒ XM_BAD_PARAM");
            std::snprintf(msg, sizeof msg, "%s 失败时 err **逐字节未变**（22 篇 §3.1）",
                          arithNames[i]);
            c.Check(std::memcmp(&guard, &guardBefore, sizeof guard) == 0, msg);

            /* err == NULL ⇒ XM_BAD_PARAM 且出参**逐字节未变** */
            XmBigReal sentinelOut = reinterpret_cast<XmBigReal>(kSentinel64);
            c.Status(arithFns[i](one, two, XM_RND_NEAREST_EVEN, &sentinelOut, nullptr),
                     XM_BAD_PARAM, "err 为空 ⇒ XM_BAD_PARAM（误差界出参必填）");
            std::snprintf(msg, sizeof msg, "%s：err 为空时其它出参**逐字节未变**",
                          arithNames[i]);
            c.Check(reinterpret_cast<uintptr_t>(sentinelOut) == kSentinel64, msg);
        }

        /* ② 失败（除零 ⇒ 值域外）⇒ err 逐字节未变 */
        XmBigReal zero = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &zero), XM_OK, "新建零实数");
        XmErrBound divGuard;
        FillSentinel(&divGuard, sizeof divGuard);
        XmErrBound divBefore = divGuard;
        XmBigReal quot = nullptr;
        c.Status(XmBigReal_Div(one, zero, XM_RND_NEAREST_EVEN, &quot, &divGuard), XM_DOMAIN,
                 "除零 ⇒ XM_DOMAIN");
        c.Check(std::memcmp(&divGuard, &divBefore, sizeof divGuard) == 0,
                "除零失败时 err **逐字节未变**（22 篇 §3.1）");

        /* ③ `XmBigReal_ToDouble`：成功 ⇒ err 被写；err == NULL ⇒ 出参未变 */
        double d = 0.0;
        XmErrBound terr = {0.0, 0.0};
        c.Status(XmBigReal_ToDouble(one, XM_RND_NEAREST_EVEN, &d, &terr), XM_OK, "ToDouble 成功");
        c.Check((terr.abs == 0.0) && (terr.rel == 0.0),
                "ToDouble（1.0，精确可表示）⇒ err = {0,0}（第一档）");
        double dsentinel = 0.0;
        FillSentinel(&dsentinel, sizeof dsentinel);
        const double dsentinelBefore = dsentinel;
        c.Status(XmBigReal_ToDouble(one, XM_RND_NEAREST_EVEN, &dsentinel, nullptr), XM_BAD_PARAM,
                 "ToDouble：err 为空 ⇒ XM_BAD_PARAM");
        c.Check(std::memcmp(&dsentinel, &dsentinelBefore, sizeof dsentinel) == 0,
                "ToDouble：err 为空时 out **逐字节未变**");
        XmBigReal_Release(quot);
        XmBigReal_Release(zero);
        XmBigReal_Release(two);
        XmBigReal_Release(one);
    }

    /* ── M2 的第三档：精度**退化** ⇒ 误差界未知（{+inf,+inf}）────────────── */
    {
        XmBigReal deg = nullptr;
        XmBigReal one = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &deg), XM_OK, "新建实数");
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &one), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(one, 1.0, XM_RND_NEAREST_EVEN, &err), XM_OK, "one := 1.0");
#if XM_HAVE_MPFR
        /* 触发降级的精度必须**超过本构型上限**（MPFR 构型上限 65536 位） */
        const int32_t overPrec = 70000;
#else
        const int32_t overPrec = 64;
#endif
        c.Status(XmBigReal_SetPrec(deg, overPrec, XM_RND_NEAREST_EVEN), XM_OK,
                 "SetPrec(超上限) 降级成功（可预知降级）");
        XmErrBound derr = {0.0, 0.0};
        XmBigReal dsum = nullptr;
        c.Status(XmBigReal_Add(deg, one, XM_RND_NEAREST_EVEN, &dsum, &derr), XM_OK,
                 "降级值参与运算");
        c.Ulp("退化值的运算误差界 abs 分量 = +inf（第三档：误差界未知）", derr.abs, PosInf(), 0.0);
        c.Ulp("退化值的运算误差界 rel 分量 = +inf（第三档：误差界未知）", derr.rel, PosInf(), 0.0);
        /* 留痕**可清除**：按可满足的精度重设 ⇒ 误差界回到有限档 */
        c.Status(XmBigReal_SetPrec(deg, 53, XM_RND_NEAREST_EVEN), XM_OK,
                 "SetPrec(53) 清除降级留痕");
        XmErrBound derr2 = {0.0, 0.0};
        XmBigReal dsum2 = nullptr;
        c.Status(XmBigReal_Add(deg, one, XM_RND_NEAREST_EVEN, &dsum2, &derr2), XM_OK,
                 "清除留痕后参与运算");
        c.Check(derr2.abs < PosInf(), "清除留痕后误差界回到有限档（不再是 +inf）");
        XmBigReal_Release(dsum2);
        XmBigReal_Release(dsum);
        XmBigReal_Release(one);
        XmBigReal_Release(deg);
    }

    /* ── M5：ToStr 的**需求长度不含**结尾 '\0' ⇒ 调用方须分配 len+1 ──────── */
    {
        XmBigReal v = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v), XM_OK, "新建实数");
        XmErrBound err = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(v, 1.5, XM_RND_NEAREST_EVEN, &err), XM_OK, "v := 1.5");
        size_t need = 0;
        c.Status(XmBigReal_ToStr(v, nullptr, 0, &need), XM_OK, "查询需求长度");
        c.Check(need == 3, "需求长度 = 3（\"1.5\" 的三个字符，**不含** '\\0'）");
        char buf[8];
        size_t written = 0;
        c.Status(XmBigReal_ToStr(v, buf, sizeof buf, &written), XM_OK, "按容量填充");
        c.Check(written == need, "写入长度 = 需求长度");
        c.Check(buf[0] == '1' && buf[1] == '.' && buf[2] == '5',
                "填充的内容 = \"1.5\"（函数**不写**结尾 '\\0'）");
        buf[written] = '\0'; /* 调用方自行补结尾（**必须**分配 len+1 字节） */
        c.Check(buf[3] == '\0', "调用方在 buf[len] 处补 '\\0' 不越界（len+1 字节够用）");
        XmBigReal_Release(v);
    }


#if XM_HAVE_MPFR
    /* ── MPFR 构型：真多精度（p > 53）的语义断言 ───────────────────────────
     *   判据原则（沿用本文件 R1）：**判据独立于被测实现** —— 用「二进有理数的
     *   精确十进制展开位数」与「误差界是否为零」作判据，不用被测实现自己的
     *   浮点结果 ⇒ 53 位路径与 p 位路径给出**不同**的读数 ⇒ 判据有判别力。
     *   ① 同一个 101 位整数在 p = 200 时**精确**（误差界 {0,0}）、在 p = 53 时
     *      **发生舍入**（误差界 > 0）⇒ 「真多精度」与「退回 f64」的结果不同。
     *   ② p = 100 的 1/3 的**精确十进制展开**恰有 100 位小数（dyadic 不变量：
     *      分子为奇 ⇒ 分母 2^100 ⇒ 十进制展开恰 100 位）⇒ 字符串长度 102；
     *      而 p = 53 的同一展开只有 53 位小数 ⇒ 长度 55 ⇒ 两构型读数可区分。
     *   ③ 五种舍入模式在 p = 100 的网格上仍然**方向性正确**。
     *   ④ 次正规 double 在 p = 200 下**精确装载**（MPFR 无次正规数，但本层指数域
     *      无下溢 ⇒ 无差异）；反向落在次正规区间仍**判域外**（本层既有口径）。
     *   ⑤ NaN 入参判坏参数（MPFR 只有一种 NaN 且符号位未指定 ⇒ 不得当语义）。
     */
    {
        /* ① p > 53 的真多精度：同一个 101 位整数在两种精度下的不同结论 */
        XmBigInt big = nullptr;
        c.Status(XmBigInt_FromStr("1267650600228229401496703205377", 10, &big), XM_OK,
                 "构造 2^100+1（101 位整数）");
        XmBigReal v200 = nullptr;
        c.Status(XmBigReal_New(200, XM_RND_NEAREST_EVEN, &v200), XM_OK, "新建 200 位实数");
        XmErrBound e200 = {0.0, 0.0};
        c.Status(XmBigReal_SetFromBigInt(v200, big, XM_RND_NEAREST_EVEN, &e200), XM_OK,
                 "整数 → 200 位实数");
        c.Check(e200.abs == 0.0, "200 位：101 位整数**精确**装载（误差界 = {0,0}）");
        char buf200[40];
        size_t n200 = 0;
        c.Status(XmBigReal_ToStr(v200, buf200, sizeof buf200, &n200), XM_OK, "200 位值的十进制展开");
        c.Check(n200 == 31u, "200 位值的十进制展开 = 31 个字符（2^100+1 逐位精确）");
        c.Check(std::strncmp(buf200, "1267650600228229401496703205377", 31) == 0,
                "200 位值的十进制展开 = \"1267650600228229401496703205377\"（逐字符相同）");

        XmBigReal v53 = nullptr;
        c.Status(XmBigReal_New(53, XM_RND_NEAREST_EVEN, &v53), XM_OK, "新建 53 位实数");
        XmErrBound e53 = {0.0, 0.0};
        c.Status(XmBigReal_SetFromBigInt(v53, big, XM_RND_NEAREST_EVEN, &e53), XM_OK,
                 "整数 → 53 位实数");
        c.Check(e53.abs > 0.0, "53 位：同一个整数**发生舍入**（误差界 > 0）⇒ 与 p 位路径可区分");
        int32_t cmp = 0;
        c.Status(XmBigReal_Cmp(v200, v53, &cmp), XM_OK, "比较两个精度下的值");
        c.Check(cmp != 0, "p = 200 与 p = 53 的值**不相同**（真多精度 ≠ 退回 f64）");

        /* ② p = 100 的 1/3：精确展开的位数随精度增长 */
        XmRational third = nullptr;
        c.Status(XmRational_FromInts(1, 3, &third), XM_OK, "构造精确的 1/3");
        XmBigReal t100 = nullptr;
        c.Status(XmBigReal_New(100, XM_RND_TOWARD_ZERO, &t100), XM_OK, "新建 100 位实数");
        XmErrBound e100 = {0.0, 0.0};
        c.Status(XmBigReal_SetFromRational(t100, third, XM_RND_TOWARD_ZERO, &e100), XM_OK,
                 "1/3 → 100 位实数（向零）");
        size_t need100 = 0;
        c.Status(XmBigReal_ToStr(t100, nullptr, 0, &need100), XM_OK, "查询 100 位展开长度");
        c.Check(need100 == 102u,
                "100 位的 1/3 的精确展开 = 102 字符（dyadic：分子为奇 ⇒ 恰 100 位小数）");

        /* ③ 舍入方向在多位网格上仍然正确 */
        XmBigReal tz = nullptr;
        XmBigReal tp = nullptr;
        c.Status(XmBigReal_New(100, XM_RND_TOWARD_ZERO, &tz), XM_OK, "新建 100 位实数（向零）");
        c.Status(XmBigReal_New(100, XM_RND_TOWARD_POS, &tp), XM_OK, "新建 100 位实数（向 +∞）");
        XmErrBound ez = {0.0, 0.0};
        XmErrBound ep = {0.0, 0.0};
        c.Status(XmBigReal_SetFromRational(tz, third, XM_RND_TOWARD_ZERO, &ez), XM_OK,
                 "向零装载 1/3");
        c.Status(XmBigReal_SetFromRational(tp, third, XM_RND_TOWARD_POS, &ep), XM_OK,
                 "向 +∞ 装载 1/3");
        int32_t cs = 0;
        c.Status(XmBigReal_Cmp(tz, tp, &cs), XM_OK, "比较两个方向的 1/3");
        c.Check(cs < 0, "p = 100 上「向零 < 向 +∞」（舍入方向在多位网格上仍然正确）");
        c.Check(ez.abs > 0.0, "向零装载 1/3 发生舍入（误差界 > 0）");

        /* ④ 次正规边界：精确装载 + 反向判域外 */
        XmBigReal sub = nullptr;
        c.Status(XmBigReal_New(200, XM_RND_NEAREST_EVEN, &sub), XM_OK, "新建 200 位实数");
        XmErrBound esub = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(sub, 5e-324, XM_RND_NEAREST_EVEN, &esub), XM_OK,
                 "最小次正规 double → 200 位实数");
        c.Check(esub.abs == 0.0, "次正规 double 精确装载（MPFR 无次正规数但无精度损失）");
        int32_t sgn = 0;
        c.Status(XmBigReal_Sign(sub, &sgn), XM_OK, "取符号");
        c.Check(sgn > 0, "次正规数未被抹成零（符号为正）");
        double back = 0.0;
        XmErrBound eback = {0.0, 0.0};
        c.Status(XmBigReal_ToDouble(sub, XM_RND_NEAREST_EVEN, &back, &eback), XM_DOMAIN,
                 "次正规区间 → f64 判域外（本层既有口径，两构型一致）");

        /* ⑤ NaN：MPFR 只有一种 NaN 且符号位未指定 ⇒ 不得当语义 */
        const double nanValue = std::bit_cast<double>(0x7FF8000000000000ULL);
        XmErrBound enan = {0.0, 0.0};
        c.Status(XmBigReal_SetFromDouble(sub, nanValue, XM_RND_NEAREST_EVEN, &enan), XM_BAD_PARAM,
                 "NaN 入参判坏参数（不把 NaN 的符号位 / 载荷当语义）");

        XmBigReal_Release(sub);
        XmBigReal_Release(tp);
        XmBigReal_Release(tz);
        XmBigReal_Release(t100);
        XmRational_Release(third);
        XmBigReal_Release(v53);
        XmBigReal_Release(v200);
        XmBigInt_Release(big);
    }
#endif /* XM_HAVE_MPFR */

    return c.Report("ArithBigReal");
}
