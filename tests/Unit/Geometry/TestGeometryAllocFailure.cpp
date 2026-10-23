/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestGeometryAllocFailure.cpp
 *  模块:   tests/Unit/Geometry（L10 计算几何） / 分配失败套件
 *  职责:   L10 的「分配失败 ⇒ XM_OOM 且不写出参」与「零分配入口不受影响」断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件盯的是 25 篇 §3 的那条契约**：「分配失败必须被处理：`XM_OOM` 是
 *      正常返回码，不是异常（异常已禁）」。改造之前 L10 用标准库动态容器
 *      （`std::vector` / `std::map`）⇒ 分配失败走 `std::terminate`（**进程终止**）
 *      ⇒ 与契约直接冲突；改造之后层内缓冲一律经 Core 的分配原语
 *      （`XmMem_Alloc` / `XmMem_Realloc`）申请并**显式判 NULL** ⇒ 失败返回
 *      `XM_OOM`（28 篇 D-45 ③ / 25 篇 §3）。
 *
 *      **R2 怎么造出"分配失败"**：库内堆内存一律走 `XmMem_Alloc`（分配器**可注入**）
 *      ⇒ 本套件用 `XmMem_SetAllocator` 注入一个"任何分配都失败"的分配器。⚠ **分配器
 *      是进程级写** ⇒ 本套件**不得并行**执行（`xmath_tests` 单进程串行跑套件 ⇒
 *      符合），且**必须还原**（用 RAII 守卫，不用裸 `if` ⇒ 断言失败时也不会把失败
 *      分配器留在全局）。策略开关放在**调用方的栈上**、经 `user` 传给分配器 ⇒
 *      **无文件作用域可变状态**（22 篇 §5）。
 *
 *      **R3 失败不写出参怎么验**：调用前把出参**逐字节**填成哨兵模式（`0xA5`
 *      ⇒ 与"全 0"可区分，能分辨"写了 0"与"根本没写"），调用后 `memcmp` 逐字节
 *      比对 ⇒ 出参**一个字节都没被改动**（22 篇 §3.1）。⚠ `structSize` / `capacity` /
 *      `vertices` / `includeCollinear` 是**入参**（须合法）⇒ 填哨兵后**回填**合法值
 *      ⇒ 失败码不会被误判成 `XM_BAD_PARAM`；**快照**取在回填之后。
 *
 *      **R4 零分配入口必须"不受影响"**：13 个**零堆分配**的入口（谓词四入口 /
 *      鲁棒构造两入口 / 包含 / 面积 / 朝向 / 两段式查询两入口 / AABB / OBB）在
 *      "任何分配都失败"的分配器下**仍须返回 XM_OK** ⇒ 这是"它们没有分配路径"的
 *      **可执行证据**（否则"`@retval` 里没写 XM_OOM"只是注释，不是事实）。
 *
 *      **R5 还原后行为复原**：还原分配器后同一组调用重新 `XM_OK`，且读数与还原前
 *      **逐位相同** ⇒ 证明失败**确由分配造成**，且"改容器不改可观测行为"成立。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Mem.h、XMath/Core/Status.h、
 *           XMath/Geometry/{Bounding,Containment,ConvexHull,Delaunay,Intersect,
 *           Polygon,Predicate}.h
 *  导出:   XmTest_GeometryAllocFailure_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）；**不得并行**（`XmMem_SetAllocator` 是进程级写）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（分配失败路径 + 零分配入口不受影响 + 还原后复原）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Bounding.h"
#include "XMath/Geometry/Containment.h"
#include "XMath/Geometry/ConvexHull.h"
#include "XMath/Geometry/Delaunay.h"
#include "XMath/Geometry/Intersect.h"
#include "XMath/Geometry/Polygon.h"
#include "XMath/Geometry/Predicate.h"

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>

int XmTest_GeometryAllocFailure_Run(void);

namespace {

/* ── 分配器注入 ─────────────────────────────────────────────────────────────
 * 策略开关放在**调用方的栈上**、经 `user` 传给分配器 ⇒ 无文件作用域可变状态（22 篇 §5）。
 */

/// 注入分配器的行为策略
struct AllocPolicy {
    bool   failAll;   ///< true = 任何分配都失败
    size_t failAbove; ///< > 此字节数的分配失败（`failAll` 为 false 时生效）
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，否则按策略放行 / 失败
/// @note 释放必须放行：否则失败路径上"释放已分配的块"会变成泄漏（ASan 当场判红）。
/// @note 重分配（ptr != NULL 且 size > 0）走 `std::realloc`：失败时**原块保持有效**
///       （这正是 `XmMem_Realloc` 的契约）。
void* TestAlloc(void* ptr, size_t size, void* user)
{
    const AllocPolicy* pol = static_cast<const AllocPolicy*>(user);
    if (size == 0u) {
        std::free(ptr); /* 释放路径照常放行（默认分配器也是 malloc 家族） */
        return nullptr;
    }
    if ((pol != nullptr) && (pol->failAll || (size > pol->failAbove))) {
        return nullptr; /* 分配失败 ⇒ XmMem_Alloc / XmMem_Realloc 返回 XM_OOM */
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原（`XmMem_SetAllocator` 是进程级写）
class AllocGuard {
public:
    explicit AllocGuard(AllocPolicy& policy) : policy_(&policy)
    {
        XmMem_SetAllocator(&TestAlloc, policy_);
    }
    ~AllocGuard()
    {
        XmMem_SetAllocator(nullptr, nullptr); /* 还原默认分配器（并清掉 user 上下文） */
    }
    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(const AllocGuard&) = delete;

private:
    AllocPolicy* policy_;
};

/* ── 哨兵与逐字节比对 ───────────────────────────────────────────────────── */

/// 出参的哨兵字节模式：`0xA5` ⇒ 与"全 0"可区分（能分辨"写了 0"与"根本没写"）
const unsigned char kSentinelByte = 0xA5u;

/// 把一块内存**逐字节**填成哨兵模式
void FillSentinel(void* dst, size_t bytes)
{
    std::memset(dst, static_cast<int>(kSentinelByte), bytes);
}

/// 两块内存是否逐字节相同
bool SameBytes(const void* a, const void* b, size_t bytes)
{
    return std::memcmp(a, b, bytes) == 0;
}

/* ── 测试数据（**全部在栈上** ⇒ 注入失败分配器期间测试侧自身零分配） ─────── */

/// 二维点集（单位方形 + 中心点）：凸包 / Delaunay 用
const XmPoint2 kPts2D[5] = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {0.5, 0.5}};

/// 二维点集（三角形）：Delaunay 用（保证至少 1 个三角形）
const XmPoint2 kTri2D[3] = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};

/// 三维点集（正四面体）：最小包围球用
const XmPoint3 kPts3D[4] = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

/// 被裁多边形（单位方形，逆时针）
const XmPoint2 kSubject[4] = {{0.25, 0.25}, {0.75, 0.25}, {0.75, 0.75}, {0.25, 0.75}};

/// 裁剪窗口（更大的方形，逆时针 ⇒ 内部在边左侧）
const XmPoint2 kWindow[4] = {{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}};

/// 构造用容差（**必须有出处**：21 篇 §3.1）
const XmTolerance kTol = {1.0e-12, 0.0, "测试用顶点合并容差：相对余量 1e-12（几何尺度 1）"};

/* ── 出参准备（**入参回填**后取快照） ────────────────────────────────────── */

/// 多边形视图（只读视图：顶点指向调用方数据，零拷贝）
XmPolygonView MakeView(const XmPoint2* verts, int64_t count)
{
    XmPolygonView v = {};
    v.structSize = static_cast<uint32_t>(sizeof(XmPolygonView));
    v.vertexCount = count;
    v.vertices = verts;
    return v;
}

/// 凸包结果（`structSize` / `includeCollinear` 是**入参**；其余是出参）
XmConvexHull MakeHull(const int64_t* indices)
{
    XmConvexHull h = {};
    h.structSize = static_cast<uint32_t>(sizeof(XmConvexHull));
    h.includeCollinear = 0;
    h.indices = indices;
    return h;
}

/// 网格结果（`structSize` 是入参；其余是出参）
XmTriMesh MakeMesh(const int64_t* triangles)
{
    XmTriMesh m = {};
    m.structSize = static_cast<uint32_t>(sizeof(XmTriMesh));
    m.triangles = triangles;
    return m;
}

/// 球结果（`structSize` 是入参；其余是出参）
XmSphere MakeSphere()
{
    XmSphere s = {};
    s.structSize = static_cast<uint32_t>(sizeof(XmSphere));
    return s;
}

/// 裁剪结果（`structSize` / `capacity` / `vertices` 是**入参**；其余是出参）
XmPolygonClipResult MakeClip(XmPoint2* vertices, int64_t capacity)
{
    XmPolygonClipResult r = {};
    r.structSize = static_cast<uint32_t>(sizeof(XmPolygonClipResult));
    r.capacity = capacity;
    r.vertices = vertices;
    return r;
}

/* ── ① 基线（**默认分配器**下：四个会分配的入口都成功） ──────────────────── */

/// 基线读数（还原后与之逐位对比 ⇒ "改容器不改可观测行为"）
struct Baseline {
    int64_t hullVertices;    ///< 凸包顶点数
    int32_t hullDimension;   ///< 凸包维度
    int64_t meshTriangles;   ///< 剖分三角形数
    double  sphereRadius;    ///< 最小包围球半径
    int64_t clipVertices;    ///< 裁剪结果顶点数
    int64_t tris[6];         ///< 剖分的三角形索引（逐位对比用）
    double  clipX[4];        ///< 裁剪结果的顶点 x（逐位对比用）
    double  clipY[4];        ///< 裁剪结果的顶点 y（逐位对比用）
};

/// 跑一遍四个会分配的入口并记录读数
/// @param[in]  c        用例台账。
/// @param[out] base     读数（成功时写入）。
/// @param[in]  quiet    true = 只跑不记断言（用于"还原后复原"的复读）。
/// @return 本次调用是否全部成功（XM_OK）。
bool RunAllocatingEntries(xmt::Case& c, Baseline* base, bool quiet)
{
    int64_t hidx[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    int64_t tris[12] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    XmPoint2 clipOut[8] = {};

    XmConvexHull hull = MakeHull(hidx);
    const XmStatus hs = XmGeometry_ConvexHull(kPts2D, 5, hidx, 8, &hull);
    if (!quiet) {
        c.Status(hs, XM_OK, "凸包：默认分配器下构造成功");
    }

    XmTriMesh mesh = MakeMesh(tris);
    const XmStatus ms = XmGeometry_Delaunay(kTri2D, 3, tris, 4, &mesh);
    if (!quiet) {
        c.Status(ms, XM_OK, "Delaunay：默认分配器下构造成功");
    }

    XmSphere sphere = MakeSphere();
    XmErrBound serr = {};
    const XmStatus ss = XmGeometry_MinEnclosingSphere(kPts3D, 4, &sphere, &serr);
    if (!quiet) {
        c.Status(ss, XM_OK, "最小包围球：默认分配器下构造成功");
    }

    XmPolygonClipResult clip = MakeClip(clipOut, 8);
    const XmPolygonView subject = MakeView(kSubject, 4);
    const XmPolygonView window = MakeView(kWindow, 4);
    const XmStatus cs = XmGeometry_PolygonClip(&subject, &window, &kTol, &clip);
    if (!quiet) {
        c.Status(cs, XM_OK, "多边形裁剪：默认分配器下构造成功");
    }

    base->hullVertices = hull.vertexCount;
    base->hullDimension = hull.dimension;
    base->meshTriangles = mesh.triangleCount;
    base->sphereRadius = sphere.radius;
    base->clipVertices = clip.vertexCount;
    for (int64_t i = 0; i < 6; ++i) {
        base->tris[i] = (i < (3 * mesh.triangleCount)) ? tris[i] : 0;
    }
    for (int64_t i = 0; i < 4; ++i) {
        base->clipX[i] = (i < clip.vertexCount) ? clipOut[i].x : 0.0;
        base->clipY[i] = (i < clip.vertexCount) ? clipOut[i].y : 0.0;
    }
    return (hs == XM_OK) && (ms == XM_OK) && (ss == XM_OK) && (cs == XM_OK);
}

/* ── ② 注入"任何分配都失败"的分配器 ⇒ 四个入口返回 XM_OOM 且不写出参 ────── */

/// 四个会分配的入口在分配失败下的行为
void TestAllocFailureOom(xmt::Case& c)
{
    AllocPolicy policy{true, static_cast<size_t>(-1)};
    AllocGuard guard(policy);

    /* ②.1 凸包 */
    {
        int64_t hidx[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        FillSentinel(hidx, sizeof hidx);
        XmConvexHull hull = MakeHull(hidx);
        FillSentinel(&hull, sizeof hull);
        /* 回填**入参**（structSize / includeCollinear / indices）⇒ 失败码不会被
         * 误判成 XM_BAD_PARAM；快照取在回填之后 ⇒ 比对的只是**出参** */
        hull.structSize = static_cast<uint32_t>(sizeof(XmConvexHull));
        hull.includeCollinear = 0;
        hull.indices = hidx;
        unsigned char hullSnap[sizeof(XmConvexHull)];
        std::memcpy(hullSnap, &hull, sizeof hullSnap);
        unsigned char idxSnap[sizeof hidx];
        std::memcpy(idxSnap, hidx, sizeof idxSnap);

        const XmStatus st = XmGeometry_ConvexHull(kPts2D, 5, hidx, 8, &hull);
        c.Status(st, XM_OOM, "分配失败 ⇒ XmGeometry_ConvexHull 返回 XM_OOM");
        c.Check(SameBytes(hullSnap, &hull, sizeof hullSnap),
                "XM_OOM 时 XmConvexHull 逐字节未被改动");
        c.Check(SameBytes(idxSnap, hidx, sizeof idxSnap),
                "XM_OOM 时凸包索引缓冲逐字节未被改动");
    }

    /* ②.2 Delaunay */
    {
        int64_t tris[12] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        FillSentinel(tris, sizeof tris);
        XmTriMesh mesh = MakeMesh(tris);
        FillSentinel(&mesh, sizeof mesh);
        mesh.structSize = static_cast<uint32_t>(sizeof(XmTriMesh));
        mesh.triangles = tris;
        unsigned char meshSnap[sizeof(XmTriMesh)];
        std::memcpy(meshSnap, &mesh, sizeof meshSnap);
        unsigned char triSnap[sizeof tris];
        std::memcpy(triSnap, tris, sizeof triSnap);

        const XmStatus st = XmGeometry_Delaunay(kTri2D, 3, tris, 4, &mesh);
        c.Status(st, XM_OOM, "分配失败 ⇒ XmGeometry_Delaunay 返回 XM_OOM");
        c.Check(SameBytes(meshSnap, &mesh, sizeof meshSnap),
                "XM_OOM 时 XmTriMesh 逐字节未被改动");
        c.Check(SameBytes(triSnap, tris, sizeof triSnap),
                "XM_OOM 时剖分索引缓冲逐字节未被改动");
    }

    /* ②.3 最小包围球 */
    {
        XmSphere sphere = MakeSphere();
        FillSentinel(&sphere, sizeof sphere);
        sphere.structSize = static_cast<uint32_t>(sizeof(XmSphere));
        unsigned char sphereSnap[sizeof(XmSphere)];
        std::memcpy(sphereSnap, &sphere, sizeof sphereSnap);
        XmErrBound err = {};
        FillSentinel(&err, sizeof err);
        unsigned char errSnap[sizeof(XmErrBound)];
        std::memcpy(errSnap, &err, sizeof errSnap);

        const XmStatus st = XmGeometry_MinEnclosingSphere(kPts3D, 4, &sphere, &err);
        c.Status(st, XM_OOM, "分配失败 ⇒ XmGeometry_MinEnclosingSphere 返回 XM_OOM");
        c.Check(SameBytes(sphereSnap, &sphere, sizeof sphereSnap),
                "XM_OOM 时 XmSphere 逐字节未被改动");
        c.Check(SameBytes(errSnap, &err, sizeof errSnap),
                "XM_OOM 时 XmErrBound 逐字节未被改动");
    }

    /* ②.4 多边形裁剪 */
    {
        XmPoint2 clipOut[8] = {};
        FillSentinel(clipOut, sizeof clipOut);
        XmPolygonClipResult clip = MakeClip(clipOut, 8);
        FillSentinel(&clip, sizeof clip);
        clip.structSize = static_cast<uint32_t>(sizeof(XmPolygonClipResult));
        clip.capacity = 8;
        clip.vertices = clipOut;
        unsigned char clipSnap[sizeof(XmPolygonClipResult)];
        std::memcpy(clipSnap, &clip, sizeof clipSnap);
        unsigned char outSnap[sizeof clipOut];
        std::memcpy(outSnap, clipOut, sizeof outSnap);
        const XmPolygonView subject = MakeView(kSubject, 4);
        const XmPolygonView window = MakeView(kWindow, 4);

        const XmStatus st = XmGeometry_PolygonClip(&subject, &window, &kTol, &clip);
        c.Status(st, XM_OOM, "分配失败 ⇒ XmGeometry_PolygonClip 返回 XM_OOM");
        c.Check(SameBytes(clipSnap, &clip, sizeof clipSnap),
                "XM_OOM 时 XmPolygonClipResult 逐字节未被改动");
        c.Check(SameBytes(outSnap, clipOut, sizeof outSnap),
                "XM_OOM 时裁剪顶点缓冲逐字节未被改动");
    }
}

/* ── ③ 零分配入口在"任何分配都失败"的分配器下**仍须成功** ──────────────── */

/// 13 个零堆分配入口：它们没有分配路径 ⇒ 失败分配器对它们**不可见**
void TestZeroAllocEntriesUnaffected(xmt::Case& c)
{
    AllocPolicy policy{true, static_cast<size_t>(-1)};
    AllocGuard guard(policy);

    /* ③.1 两段式查询（零分配） */
    int64_t cap = 0;
    c.Status(XmGeometry_ConvexHullQuery(kPts2D, 5, &cap), XM_OK,
             "分配失败 ⇒ XmGeometry_ConvexHullQuery 仍返回 XM_OK（零分配入口）");
    c.Status(XmGeometry_DelaunayQuery(kTri2D, 3, &cap), XM_OK,
             "分配失败 ⇒ XmGeometry_DelaunayQuery 仍返回 XM_OK（零分配入口）");

    /* ③.2 谓词四入口（零分配：展开算术在栈上） */
    XmPredicateResult pr = {};
    pr.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
    c.Status(XmGeometry_Orient2d(&kPts2D[0], &kPts2D[1], &kPts2D[2], &pr), XM_OK,
             "分配失败 ⇒ XmGeometry_Orient2d 仍返回 XM_OK（零分配入口）");
    pr.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
    c.Status(XmGeometry_Orient3d(&kPts3D[0], &kPts3D[1], &kPts3D[2], &kPts3D[3], &pr), XM_OK,
             "分配失败 ⇒ XmGeometry_Orient3d 仍返回 XM_OK（零分配入口）");
    pr.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
    c.Status(XmGeometry_InCircle(&kPts2D[0], &kPts2D[1], &kPts2D[2], &kPts2D[3], &pr), XM_OK,
             "分配失败 ⇒ XmGeometry_InCircle 仍返回 XM_OK（零分配入口）");
    pr.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
    c.Status(XmGeometry_InSphere(&kPts3D[0], &kPts3D[1], &kPts3D[2], &kPts3D[3], &kPts3D[0], &pr),
             XM_OK, "分配失败 ⇒ XmGeometry_InSphere 仍返回 XM_OK（零分配入口）");

    /* ③.3 鲁棒构造两入口（零分配） */
    XmIntersectResult ir = {};
    ir.structSize = static_cast<uint32_t>(sizeof(XmIntersectResult));
    c.Status(XmGeometry_SegmentIntersect(&kPts2D[0], &kPts2D[1], &kPts2D[2], &kPts2D[3], &ir), XM_OK,
             "分配失败 ⇒ XmGeometry_SegmentIntersect 仍返回 XM_OK（零分配入口）");
    ir.structSize = static_cast<uint32_t>(sizeof(XmIntersectResult));
    c.Status(XmGeometry_RayIntersect(&kPts2D[0], &kPts2D[1], &kPts2D[2], &kPts2D[3], &ir), XM_OK,
             "分配失败 ⇒ XmGeometry_RayIntersect 仍返回 XM_OK（零分配入口）");

    /* ③.4 点在多边形内（零分配） */
    XmContainment contain = XM_CONTAIN_OUTSIDE;
    XmCert cert = XM_CERT_UNVERIFIED;
    const XmPolygonView subject = MakeView(kSubject, 4);
    c.Status(XmGeometry_PointInPolygon(&kPts2D[0], &subject, &contain, &cert), XM_OK,
             "分配失败 ⇒ XmGeometry_PointInPolygon 仍返回 XM_OK（零分配入口）");

    /* ③.5 多边形面积 / 朝向（零分配） */
    double area = 0.0;
    XmErrBound aerr = {};
    c.Status(XmGeometry_PolygonArea(&subject, &area, &aerr), XM_OK,
             "分配失败 ⇒ XmGeometry_PolygonArea 仍返回 XM_OK（零分配入口）");
    XmGeomSign sign = XM_GEOM_SIGN_UNKNOWN;
    XmCert scert = XM_CERT_UNVERIFIED;
    c.Status(XmGeometry_PolygonOrientation(&subject, &sign, &scert), XM_OK,
             "分配失败 ⇒ XmGeometry_PolygonOrientation 仍返回 XM_OK（零分配入口）");

    /* ③.6 包围盒 / OBB（零分配） */
    XmAabb aabb = {};
    aabb.structSize = static_cast<uint32_t>(sizeof(XmAabb));
    XmErrBound berr = {};
    c.Status(XmGeometry_Aabb(kPts3D, 4, &aabb, &berr), XM_OK,
             "分配失败 ⇒ XmGeometry_Aabb 仍返回 XM_OK（零分配入口）");
    XmObb obb = {};
    obb.structSize = static_cast<uint32_t>(sizeof(XmObb));
    XmErrBound oerr = {};
    c.Status(XmGeometry_Obb(kPts3D, 4, &obb, &oerr), XM_OK,
             "分配失败 ⇒ XmGeometry_Obb 仍返回 XM_OK（零分配入口）");
}

/* ── ④ 还原分配器 ⇒ 行为复原（失败**确由分配造成**） ─────────────────────── */

/// 还原分配器后：四个入口重新成功，且读数与基线**逐位相同**
void TestRestoredBehaviour(xmt::Case& c, const Baseline& base)
{
    Baseline again = {};
    const bool ok = RunAllocatingEntries(c, &again, true);
    c.Check(ok, "还原分配器后四个入口重新全部返回 XM_OK");
    c.Check(again.hullVertices == base.hullVertices, "还原后凸包顶点数与基线相同");
    c.Check(again.hullDimension == base.hullDimension, "还原后凸包维度与基线相同");
    c.Check(again.meshTriangles == base.meshTriangles, "还原后剖分三角形数与基线相同");
    c.Check(again.clipVertices == base.clipVertices, "还原后裁剪顶点数与基线相同");
    c.Ulp("还原后最小包围球半径与基线逐位相同", again.sphereRadius, base.sphereRadius, 0.0);
    bool trisSame = true;
    for (int64_t i = 0; i < 6; ++i) {
        if (again.tris[i] != base.tris[i]) {
            trisSame = false;
        }
    }
    c.Check(trisSame, "还原后剖分三角形索引与基线逐位相同");
    bool clipSame = true;
    for (int64_t i = 0; i < 4; ++i) {
        if ((again.clipX[i] != base.clipX[i]) || (again.clipY[i] != base.clipY[i])) {
            clipSame = false;
        }
    }
    c.Check(clipSame, "还原后裁剪顶点坐标与基线逐位相同");
}

} /* namespace */

int XmTest_GeometryAllocFailure_Run(void)
{
    xmt::Case c;

    /* ── ① 基线（默认分配器） ───────────────────────────────────────────── */
    Baseline base = {};
    const bool baseOk = RunAllocatingEntries(c, &base, false);
    c.Check(baseOk, "默认分配器下四个会分配的入口全部成功");
    c.Check(base.hullVertices == 4, "基线：凸包顶点数 = 4（单位方形）");
    c.Check(base.hullDimension == 2, "基线：凸包维度 = 2（一般位置）");
    c.Check(base.meshTriangles == 1, "基线：三角形的 Delaunay 剖分 = 1 个三角形");
    c.Check(base.clipVertices == 4, "基线：裁剪结果顶点数 = 4（窗口包含被裁多边形）");

    /* ── ② 分配失败 ⇒ XM_OOM 且不写出参 ───────────────────────────────── */
    TestAllocFailureOom(c);

    /* ── ③ 零分配入口不受失败分配器影响 ───────────────────────────────── */
    TestZeroAllocEntriesUnaffected(c);

    /* ── ④ 还原分配器 ⇒ 行为复原 ───────────────────────────────────────── */
    TestRestoredBehaviour(c, base);

    return c.Report("GeometryAllocFailure");
}
