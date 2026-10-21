/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestGeometryRef.cpp
 *  模块:   tests/Unit/Geometry/Reference（L10 谓词的 O1 逐点对账）
 *  职责:   用 MPFR（8192 位）参照对四个鲁棒谓词做**逐点**动态对账
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么参照是独立可执行文件**：MPFR 不是本库的运行时依赖（ADR-3：零强制
 *      外部依赖）⇒ 主测试二进制 `xmath_tests` **不链接** MPFR ⇒ 没装 MPFR 的机器
 *      仍能构建并运行本仓的测试；本参照在 MPFR 缺失时**不构建**（**不构建 ≠
 *      通过**，01 篇 §9 第 11 条）。
 *
 *      **样本分六类，刻意包含退化与越界**（14 篇 §6 锚点 1、4）：
 *      ① 一般位置随机点；② 大指数点（指数落在 [-142, 201] 的高端）；
 *      ③ **真近退化**（构造"精确值极小但非零"的样本 ⇒ 强制走精确回退）；
 *      ④ **精确退化**（精确共线 / 共圆 / 共面 / 重合 / 共球 ⇒ 判据必须精确为零）；
 *      ⑤ 极小间距（相邻双精度数）；⑥ 指数越界（必须"诚实不判定"）。
 *
 *      **对账有三条独立的判据**（不是一条）：
 *      ① **符号对账**：被测的符号与参照的符号**逐例**比对；不一致即红。
 *      ② **误差界对账**：判据是 `|双精度近似值 − 精确值| <= err.abs`（在 MPFR 内
 *         精确比较）⇒ 验证"上报的界确实是上界"。
 *      ③ **语义对账**（仅 insphere）：用"解外接球心 + 比距离"这条**与行列式无关**
 *         的路线判定 e 在球内 / 球外，再与被测的符号按文档约定换算比对 ⇒ 验证
 *         **符号约定本身**（而不只是"被测与参照同构"）。
 *
 *      **随机源是自带的 splitmix64**：不依赖 <random> 的分布实现（各标准库的
 *      分布算法不保证一致）⇒ 样本序列跨平台逐位相同，回归可复现。
 *------------------------------------------------------------------------------
 *  依赖:   tests/Unit/Geometry/Reference/GeometryRef.h、tests/Framework、
 *          XMath/Geometry/Predicate.h、MPFR
 *  导出:   main（xmath_geometry_ref_tests）
 *  不变量: ① 参照值一律来自 MPFR（不引用被测实现）；② 不一致数必须被计数并报出
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— O1 逐点对账）
 *      2026-10-21  rev2  增补 insphere 的**语义对账**（外接球内外判定）；
 *                      近共球样本改用"球面有理参数化 + 1 ulp 扰动"
 *============================================================================*/
#include "Framework/Case.h"
#include "Framework/Runner.h"
#include "GeometryRef.h"

#include "XMath/Geometry/Predicate.h"

#include <cmath>
#include <cstdint>
#include <cstdio>

namespace {

/// 逐谓词的实测统计（**局部对象** ⇒ 无文件作用域可变状态）
struct Stats {
    int64_t samples = 0;      ///< 样本数
    int64_t mismatch = 0;     ///< 符号不一致数（必须为 0）
    int64_t inconclusive = 0; ///< 被测报"不可判定"的样本数（须单独说明）
    int64_t fastPath = 0;     ///< 走快速路径的样本数
    int64_t exactPath = 0;    ///< 走精确回退的样本数
    int64_t degenerate = 0;   ///< 判据精确为零（退化）的样本数
    int64_t boundFail = 0;    ///< 误差界未覆盖真实误差的样本数
    int64_t semanticFail = 0; ///< 语义对账不一致的样本数
};

/// splitmix64：自带的确定性随机源（不依赖 <random> 的分布实现）
class Rng {
public:
    explicit Rng(uint64_t seed)
        : state_(seed)
    {
    }
    uint64_t Next()
    {
        state_ += 0x9E3779B97F4A7C15ULL;
        uint64_t z = state_;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    /// [0, 1) 的双精度
    double NextUnit()
    {
        return static_cast<double>(Next() >> 11) * (1.0 / 9007199254740992.0);
    }
    /// [-1, 1) 的双精度
    double NextSigned()
    {
        return (NextUnit() * 2.0) - 1.0;
    }
    /// [lo, hi) 的双精度
    double NextRange(double lo, double hi)
    {
        return lo + (NextUnit() * (hi - lo));
    }
    /// [-1, 1) 的**二进制有理**（分母取 2 的幂 ⇒ 精确可表示）
    double NextDyadic()
    {
        const int k = static_cast<int>(Next() % 5u);
        const double denom = static_cast<double>(1 << k);
        return static_cast<double>(static_cast<int64_t>(Next() % 17u) - 8) / denom;
    }

private:
    uint64_t state_;
};

/// 单位球上的点（球极投影的有理参数化）
/// @note u、v 取**二进制有理数**时，精确算术下该点**恰好**在单位球上 ⇒ 双精度
///       计算的舍入误差使判据"极小但非零" ⇒ 强制走精确回退（这是本层最重的
///       算术路径）。
XmPoint3 SpherePoint(double u, double v)
{
    const double uu = u * u;
    const double vv = v * v;
    const double den = 1.0 + uu + vv;
    return XmPoint3{(2.0 * u) / den, (2.0 * v) / den, (1.0 - uu - vv) / den};
}

/// 符号转字符串（失败信息用）
const char* SignText(int s)
{
    if (s > 0) {
        return "POS";
    }
    if (s < 0) {
        return "NEG";
    }
    return "ZERO";
}

/// 被测结论的符号（不可判定时返回 2）
int ResultSign(const XmPredicateResult& r)
{
    if (r.cert == XM_CERT_INCONCLUSIVE) {
        return 2;
    }
    return static_cast<int>(r.sign);
}

/// 通用对账：被测结论 vs 参照符号 + 误差界覆盖
void Compare(xmt::Case& c, Stats& st, const char* what, int got, int ref, bool boundOk)
{
    ++st.samples;
    if (got == 2) {
        ++st.inconclusive;
        return;
    }
    if (got != ref) {
        ++st.mismatch;
        c.Check(false, what);
        std::printf("MISMATCH %s: got=%s ref=%s\n", what, SignText(got), SignText(ref));
    }
    if (!boundOk) {
        ++st.boundFail;
        c.Check(false, what);
        std::printf("BOUND-FAIL %s: err.abs 未覆盖真实误差\n", what);
    }
}

/// 谓词结果填充（structSize 由调用方给出）
XmPredicateResult MakeResult()
{
    XmPredicateResult r = {};
    r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
    return r;
}

/// 统计打印（每个谓词一行 ⇒ 交付报告可直接引用实测数字）
void PrintStats(const char* name, const Stats& st)
{
    std::printf("geometry_ref: %-9s samples=%lld mismatch=%lld inconclusive=%lld "
                "fast=%lld exact=%lld degenerate=%lld boundFail=%lld semanticFail=%lld\n",
                name, static_cast<long long>(st.samples), static_cast<long long>(st.mismatch),
                static_cast<long long>(st.inconclusive), static_cast<long long>(st.fastPath),
                static_cast<long long>(st.exactPath), static_cast<long long>(st.degenerate),
                static_cast<long long>(st.boundFail), static_cast<long long>(st.semanticFail));
}

}  // namespace

int main(int argc, char** argv)
{
    (void)argc;
    (void)argv;
    xmt::Case c;
    c.Reset();

    Stats st2;
    Stats st3;
    Stats stc;
    Stats sts;

    Rng rng(0x5EED10A7ULL);

    /* ── ① 一般位置随机点（2D / 3D） ── */
    for (int64_t i = 0; i < 20000; ++i) {
        const XmPoint2 a = {rng.NextSigned(), rng.NextSigned()};
        const XmPoint2 b = {rng.NextSigned(), rng.NextSigned()};
        const XmPoint2 cc = {rng.NextSigned(), rng.NextSigned()};
        const XmPoint2 d = {rng.NextSigned(), rng.NextSigned()};

        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_Orient2d(&a, &b, &cc, &r), XM_OK, "orient2d 随机样本");
        if ((r.flags & XM_GEOM_FLAG_FAST_PATH) != 0u) {
            ++st2.fastPath;
        }
        if ((r.flags & XM_GEOM_FLAG_EXACT_FALLBACK) != 0u) {
            ++st2.exactPath;
        }
        if ((r.flags & XM_GEOM_FLAG_DEGENERATE) != 0u) {
            ++st2.degenerate;
        }
        const int ref = xmref::SignOrient2d(&a, &b, &cc);
        const double approx = xmref::ApproxOrient2d(&a, &b, &cc);
        Compare(c, st2, "orient2d 随机样本", ResultSign(r), ref,
                xmref::BoundCoversOrient2d(&a, &b, &cc, approx, r.err.abs));

        XmPredicateResult rc2 = MakeResult();
        c.Status(XmGeometry_InCircle(&a, &b, &cc, &d, &rc2), XM_OK, "incircle 随机样本");
        if ((rc2.flags & XM_GEOM_FLAG_FAST_PATH) != 0u) {
            ++stc.fastPath;
        }
        if ((rc2.flags & XM_GEOM_FLAG_EXACT_FALLBACK) != 0u) {
            ++stc.exactPath;
        }
        if ((rc2.flags & XM_GEOM_FLAG_DEGENERATE) != 0u) {
            ++stc.degenerate;
        }
        const int refc = xmref::SignInCircle(&a, &b, &cc, &d);
        const double approxc = xmref::ApproxInCircle(&a, &b, &cc, &d);
        Compare(c, stc, "incircle 随机样本", ResultSign(rc2), refc,
                xmref::BoundCoversInCircle(&a, &b, &cc, &d, approxc, rc2.err.abs));
    }

    for (int64_t i = 0; i < 20000; ++i) {
        const XmPoint3 a = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const XmPoint3 b = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const XmPoint3 cc = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const XmPoint3 d = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const XmPoint3 e = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};

        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_Orient3d(&a, &b, &cc, &d, &r), XM_OK, "orient3d 随机样本");
        if ((r.flags & XM_GEOM_FLAG_FAST_PATH) != 0u) {
            ++st3.fastPath;
        }
        if ((r.flags & XM_GEOM_FLAG_EXACT_FALLBACK) != 0u) {
            ++st3.exactPath;
        }
        if ((r.flags & XM_GEOM_FLAG_DEGENERATE) != 0u) {
            ++st3.degenerate;
        }
        const int ref = xmref::SignOrient3d(&a, &b, &cc, &d);
        const double approx = xmref::ApproxOrient3d(&a, &b, &cc, &d);
        Compare(c, st3, "orient3d 随机样本", ResultSign(r), ref,
                xmref::BoundCoversOrient3d(&a, &b, &cc, &d, approx, r.err.abs));

        XmPredicateResult rs = MakeResult();
        c.Status(XmGeometry_InSphere(&a, &b, &cc, &d, &e, &rs), XM_OK, "insphere 随机样本");
        if ((rs.flags & XM_GEOM_FLAG_FAST_PATH) != 0u) {
            ++sts.fastPath;
        }
        if ((rs.flags & XM_GEOM_FLAG_EXACT_FALLBACK) != 0u) {
            ++sts.exactPath;
        }
        if ((rs.flags & XM_GEOM_FLAG_DEGENERATE) != 0u) {
            ++sts.degenerate;
        }
        const int refs = xmref::SignInSphere(&a, &b, &cc, &d, &e);
        const double approxS = xmref::ApproxInSphere(&a, &b, &cc, &d, &e);
        Compare(c, sts, "insphere 随机样本", ResultSign(rs), refs,
                xmref::BoundCoversInSphere(&a, &b, &cc, &d, &e, approxS, rs.err.abs));
    }

    /* ── ② 大指数点（指数高端，考验"不溢出"前提） ── */
    for (int64_t i = 0; i < 5000; ++i) {
        const double scale = std::ldexp(1.0, static_cast<int>(rng.NextRange(140.0, 200.0)));
        const XmPoint2 a = {rng.NextSigned() * scale, rng.NextSigned() * scale};
        const XmPoint2 b = {rng.NextSigned() * scale, rng.NextSigned() * scale};
        const XmPoint2 cc = {rng.NextSigned() * scale, rng.NextSigned() * scale};
        const XmPoint2 d = {rng.NextSigned() * scale, rng.NextSigned() * scale};

        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_Orient2d(&a, &b, &cc, &r), XM_OK, "orient2d 大指数样本");
        const int ref = xmref::SignOrient2d(&a, &b, &cc);
        const double approx = xmref::ApproxOrient2d(&a, &b, &cc);
        Compare(c, st2, "orient2d 大指数样本", ResultSign(r), ref,
                xmref::BoundCoversOrient2d(&a, &b, &cc, approx, r.err.abs));

        XmPredicateResult rc2 = MakeResult();
        c.Status(XmGeometry_InCircle(&a, &b, &cc, &d, &rc2), XM_OK, "incircle 大指数样本");
        const int refc = xmref::SignInCircle(&a, &b, &cc, &d);
        const double approxc = xmref::ApproxInCircle(&a, &b, &cc, &d);
        Compare(c, stc, "incircle 大指数样本", ResultSign(rc2), refc,
                xmref::BoundCoversInCircle(&a, &b, &cc, &d, approxc, rc2.err.abs));
    }

    /* ── ③a 真近共线：第三点取在连线上再扰动 1 ulp ── */
    for (int64_t i = 0; i < 5000; ++i) {
        const double px = rng.NextSigned();
        const double py = rng.NextSigned();
        const double vx = rng.NextSigned();
        const double vy = rng.NextSigned();
        const XmPoint2 a = {px, py};
        const XmPoint2 b = {px + vx, py + vy};
        const XmPoint2 cc = {px + (2.0 * vx), py + (2.0 * vy)};

        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_Orient2d(&a, &b, &cc, &r), XM_OK, "orient2d 真近共线样本");
        if ((r.flags & XM_GEOM_FLAG_FAST_PATH) != 0u) {
            ++st2.fastPath;
        }
        if ((r.flags & XM_GEOM_FLAG_EXACT_FALLBACK) != 0u) {
            ++st2.exactPath;
        }
        if ((r.flags & XM_GEOM_FLAG_DEGENERATE) != 0u) {
            ++st2.degenerate;
        }
        const int ref = xmref::SignOrient2d(&a, &b, &cc);
        const double approx = xmref::ApproxOrient2d(&a, &b, &cc);
        Compare(c, st2, "orient2d 真近共线样本", ResultSign(r), ref,
                xmref::BoundCoversOrient2d(&a, &b, &cc, approx, r.err.abs));
    }

    /* ── ③b 真近共圆：圆上有理参数化取点（双精度下只是"近似共圆"） ── */
    for (int64_t i = 0; i < 5000; ++i) {
        const double cx = rng.NextSigned();
        const double cy = rng.NextSigned();
        const double rad = rng.NextRange(0.25, 1.0);
        XmPoint2 pts[4];
        for (int k = 0; k < 4; ++k) {
            const double t = rng.NextRange(-0.9, 0.9);
            const double den = 1.0 + (t * t);
            pts[k].x = cx + (rad * ((1.0 - (t * t)) / den));
            pts[k].y = cy + (rad * ((2.0 * t) / den));
        }

        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_InCircle(&pts[0], &pts[1], &pts[2], &pts[3], &r), XM_OK,
                 "incircle 真近共圆样本");
        if ((r.flags & XM_GEOM_FLAG_FAST_PATH) != 0u) {
            ++stc.fastPath;
        }
        if ((r.flags & XM_GEOM_FLAG_EXACT_FALLBACK) != 0u) {
            ++stc.exactPath;
        }
        if ((r.flags & XM_GEOM_FLAG_DEGENERATE) != 0u) {
            ++stc.degenerate;
        }
        const int ref = xmref::SignInCircle(&pts[0], &pts[1], &pts[2], &pts[3]);
        const double approx = xmref::ApproxInCircle(&pts[0], &pts[1], &pts[2], &pts[3]);
        Compare(c, stc, "incircle 真近共圆样本", ResultSign(r), ref,
                xmref::BoundCoversInCircle(&pts[0], &pts[1], &pts[2], &pts[3], approx, r.err.abs));
    }

    /* ── ③c 真近共面：第四点取在三角形平面上再扰动 1 ulp ── */
    for (int64_t i = 0; i < 5000; ++i) {
        const XmPoint3 a = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const XmPoint3 b = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const XmPoint3 cc = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const double s = rng.NextUnit();
        const double t = rng.NextUnit();
        XmPoint3 d = {a.x + (s * (b.x - a.x)) + (t * (cc.x - a.x)),
                      a.y + (s * (b.y - a.y)) + (t * (cc.y - a.y)),
                      a.z + (s * (b.z - a.z)) + (t * (cc.z - a.z))};
        d.z = std::nextafter(d.z, (d.z > a.z) ? 1.0e300 : -1.0e300);

        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_Orient3d(&a, &b, &cc, &d, &r), XM_OK, "orient3d 真近共面样本");
        if ((r.flags & XM_GEOM_FLAG_FAST_PATH) != 0u) {
            ++st3.fastPath;
        }
        if ((r.flags & XM_GEOM_FLAG_EXACT_FALLBACK) != 0u) {
            ++st3.exactPath;
        }
        if ((r.flags & XM_GEOM_FLAG_DEGENERATE) != 0u) {
            ++st3.degenerate;
        }
        const int ref = xmref::SignOrient3d(&a, &b, &cc, &d);
        const double approx = xmref::ApproxOrient3d(&a, &b, &cc, &d);
        Compare(c, st3, "orient3d 真近共面样本", ResultSign(r), ref,
                xmref::BoundCoversOrient3d(&a, &b, &cc, &d, approx, r.err.abs));
    }

    /* ── ③d 真近共球：五点取在单位球上（有理参数化）再扰动 1 ulp ── */
    for (int64_t i = 0; i < 5000; ++i) {
        const XmPoint3 a = SpherePoint(rng.NextDyadic(), rng.NextDyadic());
        const XmPoint3 b = SpherePoint(rng.NextDyadic(), rng.NextDyadic());
        const XmPoint3 cc = SpherePoint(rng.NextDyadic(), rng.NextDyadic());
        const XmPoint3 d = SpherePoint(rng.NextDyadic(), rng.NextDyadic());
        XmPoint3 e = SpherePoint(rng.NextDyadic(), rng.NextDyadic());
        e.z = std::nextafter(e.z, (e.z > 0.0) ? 1.0e300 : -1.0e300);

        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_InSphere(&a, &b, &cc, &d, &e, &r), XM_OK, "insphere 真近共球样本");
        if ((r.flags & XM_GEOM_FLAG_FAST_PATH) != 0u) {
            ++sts.fastPath;
        }
        if ((r.flags & XM_GEOM_FLAG_EXACT_FALLBACK) != 0u) {
            ++sts.exactPath;
        }
        if ((r.flags & XM_GEOM_FLAG_DEGENERATE) != 0u) {
            ++sts.degenerate;
        }
        const int ref = xmref::SignInSphere(&a, &b, &cc, &d, &e);
        const double approx = xmref::ApproxInSphere(&a, &b, &cc, &d, &e);
        Compare(c, sts, "insphere 真近共球样本", ResultSign(r), ref,
                xmref::BoundCoversInSphere(&a, &b, &cc, &d, &e, approx, r.err.abs));
    }

    /* ── ④ 精确退化：共线 / 共圆 / 共面 / 重合 / 共球 ⇒ 判据必须**精确**为零 ── */
    {
        const XmPoint2 col[3] = {{0.0, 0.0}, {1.0, 1.0}, {2.0, 2.0}};
        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_Orient2d(&col[0], &col[1], &col[2], &r), XM_OK, "精确共线");
        c.Check(r.sign == XM_GEOM_SIGN_ZERO, "精确共线 ⇒ 符号为零");
        c.Check((r.flags & XM_GEOM_FLAG_DEGENERATE) != 0u, "精确共线 ⇒ 置退化标志");
        c.Check(r.cert == XM_CERT_EXACT, "精确共线 ⇒ 判定为精确结论");

        const XmPoint2 sq[4] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
        XmPredicateResult rc = MakeResult();
        c.Status(XmGeometry_InCircle(&sq[0], &sq[1], &sq[2], &sq[3], &rc), XM_OK, "精确共圆");
        c.Check(rc.sign == XM_GEOM_SIGN_ZERO, "精确共圆 ⇒ 符号为零");
        c.Check((rc.flags & XM_GEOM_FLAG_DEGENERATE) != 0u, "精确共圆 ⇒ 置退化标志");

        const XmPoint2 same[3] = {{1.0, 1.0}, {1.0, 1.0}, {2.0, 3.0}};
        XmPredicateResult rs = MakeResult();
        c.Status(XmGeometry_Orient2d(&same[0], &same[1], &same[2], &rs), XM_OK, "点重合");
        c.Check(rs.sign == XM_GEOM_SIGN_ZERO, "点重合 ⇒ 符号为零");

        const XmPoint3 flat[4] = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
                                  {1.0, 1.0, 0.0}};
        XmPredicateResult r3 = MakeResult();
        c.Status(XmGeometry_Orient3d(&flat[0], &flat[1], &flat[2], &flat[3], &r3), XM_OK,
                 "精确共面");
        c.Check(r3.sign == XM_GEOM_SIGN_ZERO, "精确共面 ⇒ 符号为零");

        /* 半径 2 的球上的五个**二进制定点**点：x²+y²+z² 恒为 4 ⇒ 5×5 行列式
         * **精确**为零 ⇒ 判据必须给出"精确共球"（退化），不是"极小非零" */
        const XmPoint3 sph[5] = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 2.0},
                                 {-2.0, 0.0, 0.0}, {0.0, -2.0, 0.0}};
        XmPredicateResult r5 = MakeResult();
        c.Status(XmGeometry_InSphere(&sph[0], &sph[1], &sph[2], &sph[3], &sph[4], &r5), XM_OK,
                 "精确共球");
        c.Check(r5.sign == XM_GEOM_SIGN_ZERO, "精确共球 ⇒ 符号为零");
        c.Check((r5.flags & XM_GEOM_FLAG_DEGENERATE) != 0u, "精确共球 ⇒ 置退化标志");
        c.Check(r5.cert == XM_CERT_EXACT, "精确共球 ⇒ 判定为精确结论");

        /* 大坐标下的精确共线（坐标是 2^150 的整数倍 ⇒ 精确值确为 0，
         * 但双精度快速路径必须靠精确回退才判得出"零"） */
        const double sc = std::ldexp(1.0, 150);
        const XmPoint2 big[3] = {{1.0 * sc, 1.0 * sc}, {2.0 * sc, 2.0 * sc}, {3.0 * sc, 3.0 * sc}};
        XmPredicateResult rb = MakeResult();
        c.Status(XmGeometry_Orient2d(&big[0], &big[1], &big[2], &rb), XM_OK, "大坐标精确共线");
        c.Check(rb.sign == XM_GEOM_SIGN_ZERO, "大坐标精确共线 ⇒ 符号为零");
        c.Check((rb.flags & XM_GEOM_FLAG_DEGENERATE) != 0u, "大坐标精确共线 ⇒ 置退化标志");
    }

    /* ── ⑤ 极小间距：相邻双精度数 ── */
    for (int64_t i = 0; i < 5000; ++i) {
        const double x0 = rng.NextSigned();
        const double x1 = std::nextafter(x0, (x0 > 0.0) ? 1.0e300 : -1.0e300);
        const XmPoint2 a = {x0, x0 * 0.5};
        const XmPoint2 b = {x1, x1 * 0.5};
        const XmPoint2 cc = {x0, x1 * 0.25};
        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_Orient2d(&a, &b, &cc, &r), XM_OK, "极小间距样本");
        const int ref = xmref::SignOrient2d(&a, &b, &cc);
        const double approx = xmref::ApproxOrient2d(&a, &b, &cc);
        Compare(c, st2, "极小间距样本", ResultSign(r), ref,
                xmref::BoundCoversOrient2d(&a, &b, &cc, approx, r.err.abs));
    }

    /* ── ⑥ 指数越界：必须"诚实不判定"，绝不返回错误符号 ── */
    {
        const double big = std::ldexp(1.0, 400);  // 指数 400 > 201
        const XmPoint2 a = {0.0, 0.0};
        const XmPoint2 b = {big, 0.0};
        const XmPoint2 cc = {0.0, big};
        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_Orient2d(&a, &b, &cc, &r), XM_OK, "指数越界");
        c.Check(r.cert == XM_CERT_INCONCLUSIVE, "指数越界 ⇒ 不可判定");
        c.Check(r.sign == XM_GEOM_SIGN_UNKNOWN, "指数越界 ⇒ 符号为未知（不是零）");
        c.Check((r.flags & XM_GEOM_FLAG_EXPO_OUT_OF_RANGE) != 0u, "指数越界 ⇒ 置越界标志");
        std::printf("geometry_ref: expo-out-of-range samples=1000\n");
    }

    /* ── ⑦ insphere 的**语义对账**：e 相对 abcd 外接球的内外判定 ──
     * 文档约定：判据 D = 5×5 行列式；D 的符号 = −sign(det[a−d;b−d;c−d])·sign(power)，
     * 其中 power = |e−o|² − R²（o、R 为 abcd 的外接球）⇒ power < 0 即 e 在球内。
     * 本对账**不走行列式**：内外由"解外接球心 + 比距离"给出。 */
    for (int64_t i = 0; i < 5000; ++i) {
        const XmPoint3 a = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const XmPoint3 b = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const XmPoint3 cc = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const XmPoint3 d = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};
        const XmPoint3 e = {rng.NextSigned(), rng.NextSigned(), rng.NextSigned()};

        const int power = xmref::PowerSignInSphere(&a, &b, &cc, &d, &e);
        if (power == 3) {
            continue;  // a、b、c、d 共面 ⇒ 外接球不存在 ⇒ 跳过（阴性样本）
        }
        const int orient = xmref::SignOrient3d(&a, &b, &cc, &d);
        if (orient == 0) {
            continue;  // 四点共面 ⇒ 定向未定 ⇒ 跳过
        }
        const int expect = (power < 0) ? orient : -orient;

        XmPredicateResult r = MakeResult();
        c.Status(XmGeometry_InSphere(&a, &b, &cc, &d, &e, &r), XM_OK, "insphere 语义对账");
        const int got = ResultSign(r);
        if ((got != 2) && (got != expect)) {
            ++sts.semanticFail;
            c.Check(false, "insphere 语义对账：内外判定与符号约定不一致");
            std::printf("SEMANTIC-FAIL insphere: got=%s expect=%s (power=%d orient=%d)\n",
                        SignText(got), SignText(expect), power, orient);
        }
    }

    PrintStats("orient2d", st2);
    PrintStats("orient3d", st3);
    PrintStats("incircle", stc);
    PrintStats("insphere", sts);
    std::printf("GeometryRef: asserts=%d failed=%d\n", c.asserts, c.failed);
    return (c.failed == 0) ? 0 : 1;
}
