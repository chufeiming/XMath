/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestGeometryPredicate.cpp
 *  模块:   tests/Unit/Geometry（L10 计算几何）
 *  职责:   鲁棒谓词的契约面测试（符号约定 / 退化 / 不可判定 / 负路径）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **符号约定必须逐个钉死**（14 篇 §2.3）：符号约定的反向是几何库最常见的
 *      互操作 bug ⇒ 本套件对四个谓词各写一组"正例 + 反例"，任何一例判反即红。
 *
 *      **"不可判定"必须与"恰好为零"区分开**（03 篇 §4.1）：本套件断言
 *      `cert == XM_CERT_INCONCLUSIVE` ⇒ `sign == XM_GEOM_SIGN_UNKNOWN`，
 *      并断言指数越界时**绝不**返回错误符号。
 *
 *      **负路径与正路径同权重**（Framework/Case.h）：每个公共 API 至少一条非
 *      法输入 + **哨兵值**验证"失败不写出参"（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Geometry/Predicate.h
 *  导出:   XmTest_GeometryPredicate_Run
 *  不变量: ① 失败不写出参（用哨兵值验证）；② 同一输入两次调用结果逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 谓词契约面测试）
 *      2026-10-22  rev2  `kSentinel` 归位：此前它是**声明后零使用**的死常量
 *                        （Clang `-Wunused-const-variable` + `-Werror` ⇒ **Clang
 *                        下整个库编译不过**，见 26 篇 A-077）⇒ 改为**真正守
 *                        `err.abs`**：失败路径若顺手写了误差界（哪怕写 0），
 *                        断言即红 ⇒ 两段式契约（22 篇 §3.1）从"只验 `sign`"
 *                        扩到**也验误差界**（与本文件不变量 ① 对齐）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Predicate.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败不写出参"（22 篇 §3.1）
/// ⚠ **必须守 `err.abs` 而不只是 `sign`**：两段式失败契约保护的是**整个出参**，
///   而误差界是最容易被"顺手写一个上界"破坏的字段（写 0 会被读成"精确"——
///   03 篇 §3.1 明确禁止）⇒ 失败后它必须**保持调用方写入的原值**。
constexpr double kSentinel = -98765.4321;

/// 谓词结果填充（structSize 由调用方给出）
XmPredicateResult MakeResult()
{
    XmPredicateResult r = {};
    r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
    return r;
}

/// orient2d 的符号约定：c 在 a→b 的左侧为正
void TestOrient2dSigns(xmt::Case& c)
{
    const XmPoint2 a{0.0, 0.0};
    const XmPoint2 b{1.0, 0.0};
    const XmPoint2 left{0.5, 1.0};
    const XmPoint2 right{0.5, -1.0};

    XmPredicateResult r = MakeResult();
    c.Status(XmGeometry_Orient2d(&a, &b, &left, &r), XM_OK, "orient2d 左侧样本");
    c.Check(r.sign == XM_GEOM_SIGN_POS, "orient2d：c 在左侧 ⇒ 符号为正");
    c.Check(r.cert == XM_CERT_EXACT, "orient2d：定号 ⇒ 判定为精确结论");

    XmPredicateResult r2 = MakeResult();
    c.Status(XmGeometry_Orient2d(&a, &b, &right, &r2), XM_OK, "orient2d 右侧样本");
    c.Check(r2.sign == XM_GEOM_SIGN_NEG, "orient2d：c 在右侧 ⇒ 符号为负");

    /* 反向输入必须给出**反向**符号（互操作 bug 的哨兵） */
    XmPredicateResult r3 = MakeResult();
    c.Status(XmGeometry_Orient2d(&b, &a, &left, &r3), XM_OK, "orient2d 反向样本");
    c.Check(r3.sign == XM_GEOM_SIGN_NEG, "orient2d：交换 a、b ⇒ 符号反号");
}

/// orient3d 的符号约定：d 在平面 abc 的"下方"（按 (b−a)×(c−a) 的法向负侧）为正
void TestOrient3dSigns(xmt::Case& c)
{
    const XmPoint3 a{0.0, 0.0, 0.0};
    const XmPoint3 b{1.0, 0.0, 0.0};
    const XmPoint3 cc{0.0, 1.0, 0.0};
    const XmPoint3 below{0.25, 0.25, -1.0};
    const XmPoint3 above{0.25, 0.25, 1.0};

    XmPredicateResult r = MakeResult();
    c.Status(XmGeometry_Orient3d(&a, &b, &cc, &below, &r), XM_OK, "orient3d 下方样本");
    c.Check(r.sign == XM_GEOM_SIGN_POS, "orient3d：d 在下方 ⇒ 符号为正");

    XmPredicateResult r2 = MakeResult();
    c.Status(XmGeometry_Orient3d(&a, &b, &cc, &above, &r2), XM_OK, "orient3d 上方样本");
    c.Check(r2.sign == XM_GEOM_SIGN_NEG, "orient3d：d 在上方 ⇒ 符号为负");
}

/// incircle 的符号约定：a、b、c 逆时针时，d 在外接圆**内**为正
void TestInCircleSigns(xmt::Case& c)
{
    const XmPoint2 a{1.0, 0.0};
    const XmPoint2 b{0.0, 1.0};
    const XmPoint2 cc{-1.0, 0.0};
    const XmPoint2 inside{0.0, 0.0};
    const XmPoint2 outside{2.0, 0.0};

    XmPredicateResult r = MakeResult();
    c.Status(XmGeometry_InCircle(&a, &b, &cc, &inside, &r), XM_OK, "incircle 圆内样本");
    c.Check(r.sign == XM_GEOM_SIGN_POS, "incircle：d 在外接圆内 ⇒ 符号为正");

    XmPredicateResult r2 = MakeResult();
    c.Status(XmGeometry_InCircle(&a, &b, &cc, &outside, &r2), XM_OK, "incircle 圆外样本");
    c.Check(r2.sign == XM_GEOM_SIGN_NEG, "incircle：d 在外接圆外 ⇒ 符号为负");

    /* 顺时针的 a、b、c ⇒ 符号整体反号（本入口不做朝向归一） */
    XmPredicateResult r3 = MakeResult();
    c.Status(XmGeometry_InCircle(&a, &cc, &b, &inside, &r3), XM_OK, "incircle 顺时针样本");
    c.Check(r3.sign == XM_GEOM_SIGN_NEG, "incircle：a、b、c 顺时针 ⇒ 符号反号");
}

/// inSphere 的符号约定：a、b、c、d 正定向时，e 在外接球**内**为正
void TestInSphereSigns(xmt::Case& c)
{
    /* 单位球上的四个轴点（a、b、c、d 正定向 ⇒ det3(a−d, b−d, c−d) > 0） */
    const XmPoint3 a{1.0, 0.0, 0.0};
    const XmPoint3 b{0.0, 1.0, 0.0};
    const XmPoint3 cc{0.0, 0.0, 1.0};
    const XmPoint3 d{-1.0, 0.0, 0.0};
    const XmPoint3 inside{0.0, 0.0, 0.0};
    const XmPoint3 outside{3.0, 0.0, 0.0};

    XmPredicateResult r = MakeResult();
    c.Status(XmGeometry_InSphere(&a, &b, &cc, &d, &inside, &r), XM_OK, "insphere 球内样本");
    c.Check(r.sign == XM_GEOM_SIGN_POS, "insphere：e 在外接球内 ⇒ 符号为正");

    XmPredicateResult r2 = MakeResult();
    c.Status(XmGeometry_InSphere(&a, &b, &cc, &d, &outside, &r2), XM_OK, "insphere 球外样本");
    c.Check(r2.sign == XM_GEOM_SIGN_NEG, "insphere：e 在外接球外 ⇒ 符号为负");
}

/// 退化是**结论**不是错误：精确共线 / 共圆 / 共面 / 重合 ⇒ 符号为零 + 退化标志
void TestDegenerate(xmt::Case& c)
{
    const XmPoint2 col[3] = {{0.0, 0.0}, {1.0, 1.0}, {2.0, 2.0}};
    XmPredicateResult r = MakeResult();
    c.Status(XmGeometry_Orient2d(&col[0], &col[1], &col[2], &r), XM_OK, "精确共线");
    c.Check(r.sign == XM_GEOM_SIGN_ZERO, "orient2d：精确共线 ⇒ 符号为零");
    c.Check((r.flags & XM_GEOM_FLAG_DEGENERATE) != 0u, "orient2d：精确共线 ⇒ 置退化标志");
    c.Check(r.cert == XM_CERT_EXACT, "orient2d：精确共线 ⇒ 判定为精确结论");

    const XmPoint2 sq[4] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
    XmPredicateResult rc = MakeResult();
    c.Status(XmGeometry_InCircle(&sq[0], &sq[1], &sq[2], &sq[3], &rc), XM_OK, "精确共圆");
    c.Check(rc.sign == XM_GEOM_SIGN_ZERO, "incircle：精确共圆 ⇒ 符号为零");
    c.Check((rc.flags & XM_GEOM_FLAG_DEGENERATE) != 0u, "incircle：精确共圆 ⇒ 置退化标志");

    const XmPoint3 flat[4] = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 1.0, 0.0}};
    XmPredicateResult r3 = MakeResult();
    c.Status(XmGeometry_Orient3d(&flat[0], &flat[1], &flat[2], &flat[3], &r3), XM_OK, "精确共面");
    c.Check(r3.sign == XM_GEOM_SIGN_ZERO, "orient3d：精确共面 ⇒ 符号为零");

    /* 半径 2 的球上的五个二进制定点：x²+y²+z² 恒为 4 ⇒ 5×5 行列式精确为零 */
    const XmPoint3 sph[5] = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 2.0},
                             {-2.0, 0.0, 0.0}, {0.0, -2.0, 0.0}};
    XmPredicateResult r5 = MakeResult();
    c.Status(XmGeometry_InSphere(&sph[0], &sph[1], &sph[2], &sph[3], &sph[4], &r5), XM_OK,
             "精确共球");
    c.Check(r5.sign == XM_GEOM_SIGN_ZERO, "insphere：精确共球 ⇒ 符号为零");
    c.Check((r5.flags & XM_GEOM_FLAG_DEGENERATE) != 0u, "insphere：精确共球 ⇒ 置退化标志");
}

/// 指数越界 ⇒ **诚实不判定**（XM_OK + INCONCLUSIVE + UNKNOWN），绝不返回错误符号
void TestInconclusive(xmt::Case& c)
{
    const double big = std::ldexp(1.0, 400);  /* 指数 400 > 201 */
    const XmPoint2 a{0.0, 0.0};
    const XmPoint2 b{big, 0.0};
    const XmPoint2 cc{0.0, big};

    XmPredicateResult r = MakeResult();
    c.Status(XmGeometry_Orient2d(&a, &b, &cc, &r), XM_OK, "指数越界返回成功");
    c.Check(r.cert == XM_CERT_INCONCLUSIVE, "指数越界 ⇒ 不可判定");
    c.Check(r.sign == XM_GEOM_SIGN_UNKNOWN, "指数越界 ⇒ 符号为未知（不是零、不是正负）");
    c.Check((r.flags & XM_GEOM_FLAG_EXPO_OUT_OF_RANGE) != 0u, "指数越界 ⇒ 置越界标志");
    c.Check((r.flags & XM_GEOM_FLAG_FAST_PATH) == 0u, "指数越界 ⇒ 不得声称走了快速路径");
}

/// 负路径：空指针 / structSize 不匹配 / NaN / Inf ⇒ BAD_PARAM 且**不写出参**
void TestNegativePaths(xmt::Case& c)
{
    const XmPoint2 a{0.0, 0.0};
    const XmPoint2 b{1.0, 0.0};
    const XmPoint2 cc{0.0, 1.0};

    /* 哨兵同时布在 `sign`（枚举）与 `err.abs`（double）两个字段上：
     * 失败路径若**顺手写了误差界**（哪怕写 0），`err.abs` 断言即红
     * ⇒ 两段式契约（22 篇 §3.1）被真正验证，而不只是"符号没变"。 */
    XmPredicateResult r = MakeResult();
    r.sign = XM_GEOM_SIGN_POS;
    r.err.abs = kSentinel;
    c.Status(XmGeometry_Orient2d(nullptr, &b, &cc, &r), XM_BAD_PARAM, "orient2d 空指针");
    c.Check(r.sign == XM_GEOM_SIGN_POS, "orient2d：失败不写出参（sign 保持哨兵）");
    c.Check(r.err.abs == kSentinel, "orient2d：失败不写出参（err.abs 保持哨兵）");

    XmPredicateResult r2 = MakeResult();
    r2.structSize = 1u;
    r2.sign = XM_GEOM_SIGN_POS;
    r2.err.abs = kSentinel;
    c.Status(XmGeometry_Orient2d(&a, &b, &cc, &r2), XM_BAD_PARAM, "orient2d structSize 不匹配");
    c.Check(r2.sign == XM_GEOM_SIGN_POS, "orient2d：失败不写出参（sign 保持哨兵）");
    c.Check(r2.err.abs == kSentinel, "orient2d：失败不写出参（err.abs 保持哨兵）");

    const XmPoint2 nan1{std::nan(""), 0.0};
    XmPredicateResult r3 = MakeResult();
    r3.sign = XM_GEOM_SIGN_POS;
    r3.err.abs = kSentinel;
    c.Status(XmGeometry_Orient2d(&a, &nan1, &cc, &r3), XM_BAD_PARAM, "orient2d NaN 坐标");
    c.Check(r3.sign == XM_GEOM_SIGN_POS, "orient2d：失败不写出参（sign 保持哨兵）");
    c.Check(r3.err.abs == kSentinel, "orient2d：失败不写出参（err.abs 保持哨兵）");

    const XmPoint2 inf1{std::numeric_limits<double>::infinity(), 0.0};
    XmPredicateResult r4 = MakeResult();
    r4.sign = XM_GEOM_SIGN_POS;
    r4.err.abs = kSentinel;
    c.Status(XmGeometry_Orient2d(&a, &inf1, &cc, &r4), XM_BAD_PARAM, "orient2d Inf 坐标");
    c.Check(r4.sign == XM_GEOM_SIGN_POS, "orient2d：失败不写出参（sign 保持哨兵）");
    c.Check(r4.err.abs == kSentinel, "orient2d：失败不写出参（err.abs 保持哨兵）");

    const XmPoint3 p3a{0.0, 0.0, 0.0};
    const XmPoint3 p3b{1.0, 0.0, 0.0};
    const XmPoint3 p3c{0.0, 1.0, 0.0};
    const XmPoint3 p3d{0.0, 0.0, 1.0};
    XmPredicateResult r5 = MakeResult();
    r5.sign = XM_GEOM_SIGN_POS;
    r5.err.abs = kSentinel;
    c.Status(XmGeometry_InSphere(&p3a, &p3b, &p3c, &p3d, nullptr, &r5), XM_BAD_PARAM,
             "insphere 空指针");
    c.Check(r5.sign == XM_GEOM_SIGN_POS, "insphere：失败不写出参（sign 保持哨兵）");
    c.Check(r5.err.abs == kSentinel, "insphere：失败不写出参（err.abs 保持哨兵）");
}

/// 确定性：同一输入两次调用结果**逐位相同**（03 篇 §6.1）
void TestDeterminism(xmt::Case& c)
{
    const XmPoint2 a{0.125, 0.25};
    const XmPoint2 b{1.5, -0.75};
    const XmPoint2 cc{0.3125, 0.0625};

    XmPredicateResult r1 = MakeResult();
    XmPredicateResult r2 = MakeResult();
    c.Status(XmGeometry_Orient2d(&a, &b, &cc, &r1), XM_OK, "orient2d 第一次");
    c.Status(XmGeometry_Orient2d(&a, &b, &cc, &r2), XM_OK, "orient2d 第二次");
    c.Check(r1.sign == r2.sign, "orient2d：两次调用符号相同");
    c.Check(r1.err.abs == r2.err.abs, "orient2d：两次调用误差界逐位相同");
    c.Check(r1.flags == r2.flags, "orient2d：两次调用标志位相同");
    c.Check(r1.exactOps == r2.exactOps, "orient2d：两次调用展开分量数相同");
}

/// 误差界语义：err.abs 非负、err.rel 恒为 0（D-22：有效上界 = max(abs, rel×|value|)）
void TestErrorBoundShape(xmt::Case& c)
{
    const XmPoint2 a{0.0, 0.0};
    const XmPoint2 b{1.0, 0.0};
    const XmPoint2 cc{0.0, 1.0};
    XmPredicateResult r = MakeResult();
    c.Status(XmGeometry_Orient2d(&a, &b, &cc, &r), XM_OK, "orient2d 误差界样本");
    c.Check(r.err.abs >= 0.0, "谓词：err.abs 非负");
    c.Check(r.err.rel == 0.0, "谓词：err.rel 恒为 0（D-22 的有效上界 = abs）");
}

}  // namespace

int XmTest_GeometryPredicate_Run(void)
{
    xmt::Case c;
    c.Reset();
    TestOrient2dSigns(c);
    TestOrient3dSigns(c);
    TestInCircleSigns(c);
    TestInSphereSigns(c);
    TestDegenerate(c);
    TestInconclusive(c);
    TestNegativePaths(c);
    TestDeterminism(c);
    TestErrorBoundShape(c);
    return c.Report("GeometryPredicate");
}
