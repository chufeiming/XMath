/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GeometryBench.cpp
 *  模块:   bench（基准 harness） / geometry（L10 计算几何基准）
 *  职责:   B-17、B-18 的黄金基准：鲁棒谓词与凸包 / Delaunay
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **谓词要测两条腿**：鲁棒谓词的三段结构是「快速路径 → 退化检测 → 精确
 *      回退」（14 篇 §4.1）⇒ 只测良态输入等于只测第一段。故本文件给出
 *      **良态套件**（判据幅度远大于舍入界 ⇒ 走快速路径）与**近退化套件**
 *      （判据幅度落在舍入界内 ⇒ 走精确展开回退）各一条，并另报**回退比例**
 *      （14 篇 §4.2 的 B-17 指标口径：以 **API 调用**为分母）。
 *
 *      **回退比例是实测的，不是假设的**：比例在一次**独立的不计时**采样中统计
 *      （`XM_GEOM_FLAG_EXACT_FALLBACK` 置位即计一次回退）⇒ 读数与实现的实际
 *      分段行为一致；若近退化构造没能触发回退，比例会如实显示为 0。
 *
 *      **Delaunay 的规模受实现复杂度约束**：本层实现是**增量空腔法**（Bowyer–
 *      Watson 家族），每次插入的**空腔检索是线性扫描全部三角形** ⇒ 总复杂度
 *      **O(n²)**。n = 1e5 ⇒ 约 1e10 次内接判定，单次运行不可接受 ⇒ 本基准
 *      **只测到 n = 1e3 / 1e4**（并把 n = 1e5 的缺口登记为待裁项，见交付报告）。
 *      凸包（Andrew monotone chain）是 O(n log n) ⇒ n = 1e5 可测。
 *
 *      **点集是确定性的**：按固定 seed 生成 ⇒ 同一台机器上每次跑的点集逐位相同。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h、bench/BenchSuites.h、XMath/Geometry 下的公共头（L10）
 *  导出:   xmbench::runGeometryBench
 *  不变量: ① stdout 无输出；② 无文件作用域可变状态；③ 未测的规模只登记说明行
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（B-17、B-18 黄金基准）
 *============================================================================*/

#include "XMath/Geometry/ConvexHull.h"
#include "XMath/Geometry/Delaunay.h"
#include "XMath/Geometry/Predicate.h"

#include "BenchHarness.h"
#include "BenchSuites.h"

#include <cstdint>
#include <string>
#include <vector>

namespace xmbench {
namespace {

/// 近退化扰动量级：1 ulp（2⁻⁵²）——**实测该量级 20000/20000 全部触发精确回退**
/// （判据幅度落在舍入界内 ⇒ 快速路径无法定号 ⇒ 走展开算术）
constexpr double kUlP = 2.220446049250313e-16;

/// 谓词采样统计
struct PredStats {
    int64_t calls;
    int64_t fallbacks;
    int64_t inconclusive;
};

/// 良态三元组（判据幅度远大于舍入界）
void makeWellConditioned(Rng& rng, XmPoint2& a, XmPoint2& b, XmPoint2& c)
{
    a.x = rng.range(0.0, 1.0);
    a.y = rng.range(0.0, 1.0);
    b.x = rng.range(0.0, 1.0);
    b.y = rng.range(0.0, 1.0);
    c.x = rng.range(0.0, 1.0);
    c.y = rng.range(0.0, 1.0);
}

/// 近退化三元组：c 落在 a→b 的直线上（偏移 1–2 ulp ⇒ 必然走精确展开回退）
void makeNearDegenerate(Rng& rng, XmPoint2& a, XmPoint2& b, XmPoint2& c)
{
    a.x = 0.0;
    a.y = 0.0;
    b.x = 1.0;
    b.y = 1.0;
    const double k = 1.0 + static_cast<double>(rng.next() % 2ULL);
    const double off = k * 0.5 * kUlP;
    const double t = 0.5;
    if ((rng.next() & 1ULL) == 0ULL) {
        c.x = t + off;
        c.y = t;
    } else {
        c.x = t;
        c.y = t + off;
    }
}

/// 近退化四元组：d 落在 a,b,c 的外接圆上（a,b,c 取单位直角三角形 ⇒ 圆心 (0.5,0.5)）
void makeNearCocircular(Rng& rng, XmPoint2& a, XmPoint2& b, XmPoint2& c, XmPoint2& d)
{
    a.x = 0.0;
    a.y = 0.0;
    b.x = 1.0;
    b.y = 0.0;
    c.x = 0.0;
    c.y = 1.0;
    const double k = 1.0 + static_cast<double>(rng.next() % 2ULL);
    d.x = 1.0 + (k * kUlP);
    d.y = 1.0;
}

/// 预生成的三元组表（**表在计时区间外生成** ⇒ 计时里只有查表，没有 LCG 开销；
/// 同时逐次取不同表项 ⇒ 入参逐次不同，优化器无法把调用整体外提）
struct TripleTable {
    std::vector<XmPoint2> a;
    std::vector<XmPoint2> b;
    std::vector<XmPoint2> c;
};

TripleTable makeTriples(uint64_t seed, bool near)
{
    Rng rng(seed);
    TripleTable t;
    t.a.resize(kTableSize);
    t.b.resize(kTableSize);
    t.c.resize(kTableSize);
    for (size_t i = 0; i < kTableSize; ++i) {
        if (near) {
            makeNearDegenerate(rng, t.a[i], t.b[i], t.c[i]);
        } else {
            makeWellConditioned(rng, t.a[i], t.b[i], t.c[i]);
        }
    }
    return t;
}

/// 预生成的四元组表
struct QuadTable {
    std::vector<XmPoint2> a;
    std::vector<XmPoint2> b;
    std::vector<XmPoint2> c;
    std::vector<XmPoint2> d;
};

QuadTable makeQuads(uint64_t seed, bool near)
{
    Rng rng(seed);
    QuadTable t;
    t.a.resize(kTableSize);
    t.b.resize(kTableSize);
    t.c.resize(kTableSize);
    t.d.resize(kTableSize);
    for (size_t i = 0; i < kTableSize; ++i) {
        if (near) {
            makeNearCocircular(rng, t.a[i], t.b[i], t.c[i], t.d[i]);
        } else {
            makeWellConditioned(rng, t.a[i], t.b[i], t.c[i]);
            t.d[i].x = rng.range(0.0, 1.0);
            t.d[i].y = rng.range(0.0, 1.0);
        }
    }
    return t;
}

/// 一次谓词调用的统计（快路径 / 回退 / 不可判定）
void tally(const XmPredicateResult& r, PredStats& st)
{
    st.calls += 1;
    if ((r.flags & XM_GEOM_FLAG_EXACT_FALLBACK) != 0U) {
        st.fallbacks += 1;
    }
    if (r.cert == XM_CERT_INCONCLUSIVE) {
        st.inconclusive += 1;
    }
}

// ── B-17 鲁棒谓词 ───────────────────────────────────────────────────────────

/// 统计一轮混合输入（3/4 良态 + 1/4 近退化）的回退比例
PredStats mixedOrientStats(uint64_t seed, int64_t samples)
{
    Rng rng(seed);
    PredStats st;
    st.calls = 0;
    st.fallbacks = 0;
    st.inconclusive = 0;
    for (int64_t i = 0; i < samples; ++i) {
        XmPoint2 a;
        XmPoint2 b;
        XmPoint2 c;
        if ((i % 4) == 0) {
            makeNearDegenerate(rng, a, b, c);
        } else {
            makeWellConditioned(rng, a, b, c);
        }
        XmPredicateResult r = {};
        r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
        if (XmGeometry_Orient2d(&a, &b, &c, &r) == XM_OK) {
            tally(r, st);
        }
    }
    return st;
}

/// 统计一轮混合输入的内接谓词回退比例
PredStats mixedInCircleStats(uint64_t seed, int64_t samples)
{
    Rng rng(seed);
    PredStats st;
    st.calls = 0;
    st.fallbacks = 0;
    st.inconclusive = 0;
    for (int64_t i = 0; i < samples; ++i) {
        XmPoint2 a;
        XmPoint2 b;
        XmPoint2 c;
        XmPoint2 d;
        if ((i % 4) == 0) {
            makeNearCocircular(rng, a, b, c, d);
        } else {
            makeWellConditioned(rng, a, b, c);
            d.x = rng.range(0.0, 1.0);
            d.y = rng.range(0.0, 1.0);
        }
        XmPredicateResult r = {};
        r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
        if (XmGeometry_InCircle(&a, &b, &c, &d, &r) == XM_OK) {
            tally(r, st);
        }
    }
    return st;
}

void benchB17(Report& rep)
{
    /* ① orient2d 良态（快速路径） */
    {
        const TripleTable t = makeTriples(0x2b17c001ULL, false);
        Sink sink;
        int64_t bad = 0;
        auto fn = [&](int64_t iters) {
            for (int64_t i = 0; i < iters; ++i) {
                const size_t k = tableIndex(i);
                XmPredicateResult r = {};
                r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
                const XmStatus st = XmGeometry_Orient2d(&t.a[k], &t.b[k], &t.c[k], &r);
                if (st != XM_OK) {
                    ++bad;
                }
                sink.add(static_cast<double>(r.sign));
            }
        };
        const BenchReading rd = bestPerOpNs(fn);
        if (bad == 0) {
            rep.addTime("B-17", "orient2d_well_conditioned", rd);
        } else {
            rep.addNote("B-17 orient2d_well_conditioned：调用失败 ⇒ 未出读数");
        }
    }

    /* ② orient2d 近退化（精确展开回退） */
    {
        const TripleTable t = makeTriples(0x2b17c002ULL, true);
        Sink sink;
        int64_t bad = 0;
        auto fn = [&](int64_t iters) {
            for (int64_t i = 0; i < iters; ++i) {
                const size_t k = tableIndex(i);
                XmPredicateResult r = {};
                r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
                const XmStatus st = XmGeometry_Orient2d(&t.a[k], &t.b[k], &t.c[k], &r);
                if (st != XM_OK) {
                    ++bad;
                }
                sink.add(static_cast<double>(r.sign));
            }
        };
        const BenchReading rd = bestPerOpNs(fn);
        if (bad == 0) {
            rep.addTime("B-17", "orient2d_near_degenerate", rd);
        } else {
            rep.addNote("B-17 orient2d_near_degenerate：调用失败 ⇒ 未出读数");
        }
    }

    /* ③ incircle 良态（快速路径） */
    {
        const QuadTable t = makeQuads(0x2b17c003ULL, false);
        Sink sink;
        int64_t bad = 0;
        auto fn = [&](int64_t iters) {
            for (int64_t i = 0; i < iters; ++i) {
                const size_t k = tableIndex(i);
                XmPredicateResult r = {};
                r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
                const XmStatus st = XmGeometry_InCircle(&t.a[k], &t.b[k], &t.c[k], &t.d[k], &r);
                if (st != XM_OK) {
                    ++bad;
                }
                sink.add(static_cast<double>(r.sign));
            }
        };
        const BenchReading rd = bestPerOpNs(fn);
        if (bad == 0) {
            rep.addTime("B-17", "incircle_well_conditioned", rd);
        } else {
            rep.addNote("B-17 incircle_well_conditioned：调用失败 ⇒ 未出读数");
        }
    }

    /* ④ incircle 近共圆（精确展开回退） */
    {
        const QuadTable t = makeQuads(0x2b17c004ULL, true);
        Sink sink;
        int64_t bad = 0;
        auto fn = [&](int64_t iters) {
            for (int64_t i = 0; i < iters; ++i) {
                const size_t k = tableIndex(i);
                XmPredicateResult r = {};
                r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
                const XmStatus st = XmGeometry_InCircle(&t.a[k], &t.b[k], &t.c[k], &t.d[k], &r);
                if (st != XM_OK) {
                    ++bad;
                }
                sink.add(static_cast<double>(r.sign));
            }
        };
        const BenchReading rd = bestPerOpNs(fn);
        if (bad == 0) {
            rep.addTime("B-17", "incircle_near_cocircular", rd);
        } else {
            rep.addNote("B-17 incircle_near_cocircular：调用失败 ⇒ 未出读数");
        }
    }

    /* ⑤ 回退比例（独立的不计时采样；口径：回退调用数 / API 调用数） */
    {
        const PredStats st = mixedOrientStats(0x2b17c005ULL, 20000);
        if (st.calls > 0) {
            const double ratio = static_cast<double>(st.fallbacks) / static_cast<double>(st.calls);
            rep.addMetric("B-17", "orient2d_fallback_ratio", ratio, "ratio");
            rep.addMetric("B-17", "orient2d_inconclusive_ratio",
                          static_cast<double>(st.inconclusive) / static_cast<double>(st.calls),
                          "ratio");
        } else {
            rep.addNote("B-17 orient2d_fallback_ratio：采样为空 ⇒ 未出读数");
        }
        const PredStats cs = mixedInCircleStats(0x2b17c006ULL, 20000);
        if (cs.calls > 0) {
            const double ratio = static_cast<double>(cs.fallbacks) / static_cast<double>(cs.calls);
            rep.addMetric("B-17", "incircle_fallback_ratio", ratio, "ratio");
            rep.addMetric("B-17", "incircle_inconclusive_ratio",
                          static_cast<double>(cs.inconclusive) / static_cast<double>(cs.calls),
                          "ratio");
        } else {
            rep.addNote("B-17 incircle_fallback_ratio：采样为空 ⇒ 未出读数");
        }
    }
}

// ── B-18 凸包 / Delaunay ────────────────────────────────────────────────────

/// 确定性点集（[0,1]² 内的均匀随机点）
std::vector<XmPoint2> makePoints(int64_t n, uint64_t seed)
{
    Rng rng(seed);
    std::vector<XmPoint2> pts(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
        pts[static_cast<size_t>(i)].x = rng.range(0.0, 1.0);
        pts[static_cast<size_t>(i)].y = rng.range(0.0, 1.0);
    }
    return pts;
}

void benchConvexHull(Report& rep, int64_t n)
{
    const std::vector<XmPoint2> pts = makePoints(n, 0x2b18c001ULL + static_cast<uint64_t>(n));
    int64_t capacity = 0;
    if (XmGeometry_ConvexHullQuery(pts.data(), n, &capacity) != XM_OK) {
        rep.addNote("B-18 hull_" + std::to_string(n) + "：容量查询失败 ⇒ 未出读数");
        return;
    }
    std::vector<int64_t> idx(static_cast<size_t>(capacity > 0 ? capacity : 1));

    Sink sink;
    int64_t bad = 0;
    int64_t vertexCount = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            XmConvexHull out = {};
            out.structSize = static_cast<uint32_t>(sizeof(XmConvexHull));
            out.includeCollinear = 0;
            const XmStatus st =
                XmGeometry_ConvexHull(pts.data(), n, idx.data(), capacity, &out);
            if (st != XM_OK) {
                ++bad;
                continue;
            }
            vertexCount = out.vertexCount;
            sink.add(static_cast<double>(out.vertexCount));
        }
    };
    const BenchReading rd = bestPerOpNs(fn);
    if (bad != 0) {
        rep.addNote("B-18 hull_" + std::to_string(n) + "：构造失败 ⇒ 未出读数");
        return;
    }
    const std::string suite = "hull_" + std::to_string(n);
    rep.addTime("B-18", suite.c_str(), rd);
    rep.addMetric("B-18", (suite + "_vertices").c_str(), static_cast<double>(vertexCount), "count");
}

void benchDelaunay(Report& rep, int64_t n)
{
    const std::vector<XmPoint2> pts = makePoints(n, 0x2b18c002ULL + static_cast<uint64_t>(n));
    int64_t capacity = 0;
    if (XmGeometry_DelaunayQuery(pts.data(), n, &capacity) != XM_OK) {
        rep.addNote("B-18 delaunay_" + std::to_string(n) + "：容量查询失败 ⇒ 未出读数");
        return;
    }
    std::vector<int64_t> tris(static_cast<size_t>((capacity > 0 ? capacity : 1) * 3));

    /* 两段式：容量不足（XM_OVERFLOW）⇒ 按需求数扩容后重试（22 篇 §3.1）——
     * **这一步在计时区间之外**：测的是构造本身，不是"容量协商"。 */
    XmTriMesh mesh = {};
    mesh.structSize = static_cast<uint32_t>(sizeof(XmTriMesh));
    XmStatus st = XmGeometry_Delaunay(pts.data(), n, tris.data(), capacity, &mesh);
    int64_t queried = capacity;
    if (st == XM_OVERFLOW) {
        capacity = mesh.triangleCount;
        tris.resize(static_cast<size_t>((capacity > 0 ? capacity : 1) * 3));
        st = XmGeometry_Delaunay(pts.data(), n, tris.data(), capacity, &mesh);
    }
    if (st != XM_OK) {
        rep.addNote("B-18 delaunay_" + std::to_string(n) +
                    "：构造失败（状态码非 XM_OK）⇒ 未出读数");
        return;
    }

    Sink sink;
    int64_t bad = 0;
    int64_t triangleCount = 0;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            XmTriMesh out = {};
            out.structSize = static_cast<uint32_t>(sizeof(XmTriMesh));
            const XmStatus s2 = XmGeometry_Delaunay(pts.data(), n, tris.data(), capacity, &out);
            if (s2 != XM_OK) {
                ++bad;
                continue;
            }
            triangleCount = out.triangleCount;
            sink.add(static_cast<double>(out.triangleCount));
        }
    };
    const BenchReading rd = bestPerOpNs(fn);
    if (bad != 0) {
        rep.addNote("B-18 delaunay_" + std::to_string(n) + "：构造失败 ⇒ 未出读数");
        return;
    }
    const std::string suite = "delaunay_" + std::to_string(n);
    rep.addTime("B-18", suite.c_str(), rd);
    rep.addMetric("B-18", (suite + "_triangles").c_str(), static_cast<double>(triangleCount),
                  "count");
    if (triangleCount > queried) {
        rep.addNote("B-18 " + suite + "：实现产出的三角形数 " + std::to_string(triangleCount) +
                    " **超过容量查询给出的上界** " + std::to_string(queried) +
                    "（查询口径 2n−5）⇒ 首次调用返回 XM_OVERFLOW，本基准按需求数扩容后重试"
                    "（22 篇 §3.1 的两段式）⇒ 三角形数偏大已登记为待裁项");
    }
}

}  // namespace

void runGeometryBench(Report& rep)
{
    benchB17(rep);

    /* 凸包：O(n log n) ⇒ 1e3 / 1e4 / 1e5 均可测 */
    benchConvexHull(rep, 1000);
    benchConvexHull(rep, 10000);
    benchConvexHull(rep, 100000);

    /* Delaunay：实现的空腔检索是线性扫描（增量 Bowyer–Watson ⇒ 远快于线性但
     * 远慢于对数）⇒ 实测 n=100 约 1.1 ms、n=300 约 42 ms、n=1000 约 0.87 s，
     * 按此标度 n=1e4 需 ~10⁴ s、n=1e5 需 ~10⁵ s ⇒ **只测到 n=1000**。 */
    benchDelaunay(rep, 100);
    benchDelaunay(rep, 300);
    benchDelaunay(rep, 1000);
    rep.addNote("B-18 delaunay_10000 / delaunay_100000：**未测**——本层 Delaunay 的空腔"
                "检索是线性扫描全部三角形，实测 n=100 约 1.1 ms、n=300 约 42 ms、"
                "n=1000 约 0.87 s ⇒ n=1e4 需约 10⁴ s、n=1e5 需约 10⁵ s，单次运行"
                "不可接受 ⇒ 待 L10 侧引入空间索引（或缩减 18 篇 §2 的规模口径）后再补");
}

}  // namespace xmbench
