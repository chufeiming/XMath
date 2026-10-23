/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Delaunay.cpp
 *  模块:   geometry（L10 计算几何） / shape（组合结构）
 *  职责:   二维 Delaunay 三角剖分（增量空腔法 + 确定性 tie-break）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **拓扑由 `incircle` 的精确符号决定**（`txt/XMath/14_L10计算几何设计.md
 *      §4.7`）：本实现用**增量空腔法**（Bowyer–Watson 家族）：把落进某三角形
 *      外接圆（**闭**圆盘）的三角形取空，用新点对空腔边界做扇形三角化 ⇒ 每次
 *      插入后仍是 Delaunay 剖分。空腔判定用的是本层的鲁棒 `incircle`（精确符号）
 *      ⇒ 近共圆输入不会被浮点噪声误判。
 *
 *      **共圆退化必须钉死 tie-break**（14 篇 §4.7）：≥4 点共圆时剖分有无穷多种
 *      合法解 ⇒ 若实现的选择依赖哈希序、指针序或浮点噪声，同一输入在不同机器上
 *      会给出**不同**剖分 ⇒ 破坏"位级可复现"（03 篇 §6.1）。本实现的裁定：
 *      ① **插入顺序**钉死为"按坐标位型全序排序后的固定次序"；② 共圆时按
 *      **闭**圆盘处理（把共圆点并入空腔）⇒ 拓扑由插入顺序唯一确定；③ 共圆事件
 *      计入 `cocircularCount` 并把 `exact` 置 0 ⇒ 调用方知道"拓扑确定，但未被
 *      证明正确"。
 *
 *      **本层不承诺"无小角 / 大角"**（14 篇 §4.7）：那是网格生成器的保证 ⇒ 本层
 *      只**回报**质量量（最小内角、最大外接圆半径/最短边比），不作保证；其中最小
 *      内角的角度值改调 L7 的 `XmSpecial_Atan2`（28 篇 D-25 裁定：层内另造一份
 *      atan2 会破坏单一实现点原则；L10 → L7 是向下依赖 ⇒ 合法）。
 *
 *      **初始剖分必须先翻成 Delaunay 剖分（rev3 的根因修复）**：增量空腔法的
 *      空腔（= 外接圆含新点的三角形集合）只有在**插入前的剖分本身是 Delaunay
 *      剖分**时才保证是**单个连通盘**且以新点为核 ⇒ 空腔边界才能成一条简单环。
 *      **凸包扇形不是 Delaunay 剖分**（扇形里可能有极扁的三角形 ⇒ 外接圆巨大 ⇒
 *      把远处的三角形也吃进空腔）⇒ 空腔断成多块 ⇒ 边界贪心串接把多块拼成一条
 *      **假环** ⇒ 产出反向 / 重叠三角形 ⇒ 剖分非法（实测三角形数暴增到 ~49n，而
 *      平面剖分的几何上界是 `2n−2−h`）⇒ 且面积和远超凸包面积、欧拉示性数 ≠ 1。
 *      故插入前用 **Lawson 边翻转**把扇形翻成 Delaunay 剖分（判据用本层鲁棒
 *      `incircle`；共圆恰为 0 时不翻 ⇒ 确定性 tie-break 不受影响）。
 *
 *      **层内动态内存一律走 Core 的分配原语**（28 篇 D-45 ③；25 篇 §3）：本层
 *      的工作区（排序 / 去重 / 点副本 / 三角形表 / 边表 / 空腔 / 边界 / 环）**全部
 *      与调用方给的点数成正比** ⇒ 分配量由**调用方**决定 ⇒ 无可证上界 ⇒ 不能走
 *      "有界分配"路线。本仓以 `-fno-exceptions` 构建 ⇒ `std::vector` / `std::map`
 *      分配失败会抛 `std::bad_alloc` ⇒ `std::terminate` ⇒ **进程终止**，而不是返回
 *      `XM_OOM` ⇒ 故全部换成经 `XmMem_Alloc` / `XmMem_Realloc` 申请并**显式判
 *      NULL** 的层内缓冲（`xm::geom::GeomBuf`）与**有序数组**边表（`EdgeTable`）
 *      ⇒ 分配失败返回 `XM_OOM` 且**不写任何出参**（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/delaunay（公共契约面）、geometry/predicate（XmPoint2、
 *          XmGeometry_InCircle、XmGeometry_ConvexHull）、special/elementary
 *          （`XmSpecial_Atan2`；28 篇 D-25 的 L10 → L7 向下依赖）、
 *          geometry/internal/geometrycommon（指数守卫）、
 *          geometry/internal/pointorder（位型全序）、
 *          geometry/internal/alloc（层内临时缓冲：经 Core 分配原语申请，
 *          分配失败 ⇒ XM_OOM）
 *  导出:   XmGeometry_DelaunayQuery、XmGeometry_Delaunay
 *  不变量: ① 三角形索引指向**调用方点集**（零拷贝）；② 同一输入集两次运行的
 *          剖分逐位一致（确定性 tie-break）；③ 失败路径不写 out，容量不足时
 *          （XM_OVERFLOW）写需求数；④ 凸包索引缓冲的 `size()` 恒等于其容量
 *          （回填走裸指针 ⇒ `size()` 必须等于容量，否则 `operator[]` 越界）；
 *          ⑤ 插入前的剖分恒为 Delaunay 剖分 ⇒ 空腔恒为单个连通盘
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— Delaunay）
 *      2026-10-21  rev2  修凸包索引缓冲的 reserve/resize 越界（Dev 构型 abort 的
 *                     根因）、并按 28 篇 D-25 把最小内角改调 L7 的 `XmSpecial_Atan2`
 *      2026-10-21  rev3  修**剖分非法**（三角形数 ~49n，远超几何上界 2n−2−h）：
 *                     插入前用 Lawson 边翻转把初始凸包扇形翻成 Delaunay 剖分
 *      2026-10-23  rev4  动态内存归口：`std::vector` / `std::map` 全部换成经 Core
 *                     分配原语申请的层内缓冲与**有序数组**边表 ⇒ 分配失败返回
 *                     XM_OOM，**不**进程终止（28 篇 D-45 ③；25 篇 §3）；边表的
 *                     成员序**保序** ⇒ 翻边结果与 rev3 逐位相同
 *============================================================================*/
#include "XMath/Geometry/Delaunay.h"

#include "Geometry/Internal/XmI_Alloc.h"
#include "Geometry/Internal/XmI_GeometryCommon.h"
#include "Geometry/Internal/XmI_PointOrder.h"

#include "XMath/Special/Elementary.h"
#include "XMath/Geometry/ConvexHull.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>

namespace {

/// 三角形（顶点下标指向**去重排序后**的点数组）
struct Tri {
    int64_t a;  ///< 第一顶点
    int64_t b;  ///< 第二顶点
    int64_t c;  ///< 第三顶点
};

/// 有向边（起点、终点）
struct Edge {
    int64_t u;  ///< 起点
    int64_t v;  ///< 终点
};

/// 无向边的键（按顶点号排序 ⇒ 同一无向边有同一键）
/// @note **自建 POD 而不用 `std::pair`**：`std::pair` 的拷贝赋值在 C++23 起是
///       **受约束**的 defaulted 函数 ⇒ 不再是 trivial ⇒ 不能放进层内的
///       "可平凡复制"缓冲（`GeomBuf` 的硬要求）⇒ 故此处自建 POD 键。
struct EdgeKey {
    int64_t u;  ///< 较小的顶点号
    int64_t v;  ///< 较大的顶点号
};

/// 两个边键是否同一条无向边
inline bool operator==(const EdgeKey& a, const EdgeKey& b)
{
    return (a.u == b.u) && (a.v == b.v);
}

/// 两个边键的先后（按 (u, v) 字典序 ⇒ 可 `std::sort` / `std::equal_range`）
inline bool operator<(const EdgeKey& a, const EdgeKey& b)
{
    if (a.u != b.u) {
        return a.u < b.u;
    }
    return a.v < b.v;
}

/// （边键，所属三角形号）对
struct EdgePair {
    EdgeKey key;  ///< 边键
    int64_t tri;  ///< 所属三角形下标
};

/// 两个对的先后（按（边键，三角形号）字典序 ⇒ 建表时同键成员按三角形号升序）
inline bool operator<(const EdgePair& a, const EdgePair& b)
{
    if (!(a.key == b.key)) {
        return a.key < b.key;
    }
    return a.tri < b.tri;
}

/// 无向边的键（按顶点号排序 ⇒ 同一无向边有同一键）
/// @param[in] u 顶点号之一。
/// @param[in] v 顶点号之另一。
/// @return 排序后的键（`u <= v`）。
inline EdgeKey MakeEdgeKey(int64_t u, int64_t v)
{
    EdgeKey k;
    if (u < v) {
        k.u = u;
        k.v = v;
    } else {
        k.u = v;
        k.v = u;
    }
    return k;
}

/// 三角形的有向面积的两倍（> 0 = 逆时针）
double SignedArea2(const XmPoint2& a, const XmPoint2& b, const XmPoint2& c)
{
    return ((b.x - a.x) * (c.y - a.y)) - ((b.y - a.y) * (c.x - a.x));
}

/// 三角形中与无向边键对应的**有向**边 (u,v) 与第三个顶点 w
/// @param[out] u 边的起点（三角形内的遍历方向）
/// @param[out] v 边的终点
/// @param[out] w 第三个顶点
/// @return 三角形不含该边 ⇒ false
bool DirectedEdgeOf(const Tri& t, const EdgeKey& key, int64_t& u, int64_t& v, int64_t& w)
{
    const int64_t vs[3] = {t.a, t.b, t.c};
    for (int e = 0; e < 3; ++e) {
        const int64_t a = vs[e];
        const int64_t b = vs[(e + 1) % 3];
        const int64_t c = vs[(e + 2) % 3];
        if (MakeEdgeKey(a, b) == key) {
            u = a;
            v = b;
            w = c;
            return true;
        }
    }
    return false;
}

/// 边表的一条记录：一条无向边 + 使用它的三角形（**按插入序**）
struct EdgeRec {
    EdgeKey key;   ///< 无向边的键
    int64_t m0;    ///< 第一个使用该边的三角形
    int64_t m1;    ///< 第二个使用该边的三角形
    int32_t count; ///< 使用该边的三角形个数（> 2 ⇒ 非流形 ⇒ 不可翻）
    int32_t dead;  ///< 1 = 已被删除（墓碑；键位保留 ⇒ 二分查找仍可用）
};

/**
 * @brief 边 → 三角形的表（**有序数组 + 二分查找**；成员表**保序**）。[INTERNAL]
 *
 * **为什么不用 `std::map`**：`std::map` 的节点由堆分配 ⇒ 分配失败抛异常 ⇒ 本仓
 * （`-fno-exceptions`）会 `std::terminate`（**进程终止**）而不是返回 `XM_OOM`
 * （28 篇 D-45 ③；25 篇 §3）。故改用**有序数组**：键按 `EdgeKey` 升序 ⇒ 二分
 * 查找；**成员表保序**（与 `std::map` 的 `push_back` 序**逐位一致**）⇒ 翻边时
 * "哪个三角形是 t1、哪个是 t2"的判定与 `std::map` 版**完全相同** ⇒ 剖分结果
 * 逐位不变（这是本层"改容器不改可观测行为"的硬要求）。
 *
 * **墓碑（dead）**：删除一条边时**只置标志位**、不物理移除 ⇒ 键位保留 ⇒ 二分
 * 查找仍然有效；再次用到同一键时**复活**并把成员表**重新开始** ⇒ 与
 * `std::map` 的"erase 后 `operator[]` 得到一个空列表"语义一致。
 *
 * **成员表只存前两个成员**：一条无向边在**流形**三角剖分里至多被 2 个三角形
 * 使用（内部边 2、边界边 1）⇒ `count ≤ 2` ⇒ 前两个成员即全部。若 `count > 2`
 * （非流形，合法剖分里不会发生），表**只记前两个**且 `count` 仍如实计数 ⇒
 * 调用方的"`count != 2` ⇒ 不可翻"判据照旧生效 ⇒ 与 `std::map` 版同结论。
 */
class EdgeTable {
public:
    /// 由"（边键，三角形号）"的**有序**对数组一次性建表
    /// @param[in] pairs 已按（键，三角形号）升序排好的对数组。
    /// @return XmStatus 成功返回 XM_OK。
    /// @retval XM_OOM 分配失败。
    XmStatus Build(const xm::geom::GeomBuf<EdgePair>& pairs)
    {
        const int64_t n = pairs.Size();
        XmStatus st = recs_.ResizeNoInit(n);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        int64_t w = 0;
        for (int64_t i = 0; i < n; ++i) {
            const EdgePair& p = pairs[i];
            if ((w > 0) && (recs_[w - 1].key == p.key)) {
                /* 同一键的**后续**成员 ⇒ 追加（保序） */
                EdgeRec& r = recs_[w - 1];
                if (r.count == 0) {
                    r.m0 = p.tri;
                } else if (r.count == 1) {
                    r.m1 = p.tri;
                }
                ++r.count;
            } else {
                EdgeRec& r = recs_[w];
                r.key = p.key;
                r.m0 = p.tri;
                r.m1 = 0;
                r.count = 1;
                r.dead = 0;
                ++w;
            }
        }
        return recs_.ResizeNoInit(w);
    }

    /// 查一条边的记录下标（找不到或已删除 ⇒ -1）
    /// @param[in] key 无向边的键。
    /// @return 记录下标；不存在 ⇒ -1。
    int64_t Find(const EdgeKey& key) const
    {
        const int64_t idx = FindRaw(key);
        if (idx < 0) {
            return -1;
        }
        return (recs_[idx].dead != 0) ? -1 : idx;
    }

    /// 追加一个使用该边的三角形（键不存在 ⇒ 新建记录；键已删除 ⇒ 复活并重开成员表）
    /// @param[in] key 无向边的键。
    /// @param[in] tri 使用该边的三角形下标。
    /// @return XmStatus 成功返回 XM_OK。
    /// @retval XM_OOM 分配失败。
    XmStatus AddMember(const EdgeKey& key, int64_t tri)
    {
        const int64_t idx = FindRaw(key);
        if (idx >= 0) {
            EdgeRec& r = recs_[idx];
            if (r.dead != 0) {
                /* 复活 ⇒ 成员表重新开始（等价于 `std::map` 的 erase 后 `operator[]`） */
                r.dead = 0;
                r.count = 0;
                r.m0 = 0;
                r.m1 = 0;
            }
            if (r.count == 0) {
                r.m0 = tri;
            } else if (r.count == 1) {
                r.m1 = tri;
            }
            ++r.count;
            return XM_OK;
        }
        /* 新键 ⇒ 插入到有序位置（键位空 ⇒ 成员表从零开始） */
        int64_t lo = 0;
        int64_t hi = recs_.Size();
        while (lo < hi) {
            const int64_t mid = lo + ((hi - lo) / 2);
            if (recs_[mid].key < key) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        const int64_t pos = lo;
        XmStatus st = recs_.EnsureCapacity(recs_.Size() + 1);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = recs_.ResizeNoInit(recs_.Size() + 1);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        for (int64_t i = recs_.Size() - 1; i > pos; --i) {
            recs_[i] = recs_[i - 1];
        }
        EdgeRec& fresh = recs_[pos];
        fresh.key = key;
        fresh.m0 = tri;
        fresh.m1 = 0;
        fresh.count = 1;
        fresh.dead = 0;
        return XM_OK;
    }

    /// 把某个成员**原地**换成另一个（找不到旧成员 ⇒ 不动）
    /// @param[in] key      无向边的键。
    /// @param[in] oldOwner 旧归属三角形。
    /// @param[in] newOwner 新归属三角形。
    void SetMember(const EdgeKey& key, int64_t oldOwner, int64_t newOwner)
    {
        const int64_t idx = Find(key);
        if (idx < 0) {
            return;
        }
        EdgeRec& r = recs_[idx];
        if ((r.count >= 1) && (r.m0 == oldOwner)) {
            r.m0 = newOwner;
            return;
        }
        if ((r.count >= 2) && (r.m1 == oldOwner)) {
            r.m1 = newOwner;
        }
    }

    /// 删除一条边（墓碑；键位保留 ⇒ 二分查找仍可用）
    /// @param[in] key 无向边的键。
    void Erase(const EdgeKey& key)
    {
        const int64_t idx = FindRaw(key);
        if (idx >= 0) {
            recs_[idx].dead = 1;
        }
    }

    /// 取一条记录（调用方保证下标合法）
    /// @param[in] i 记录下标。
    /// @return 该记录的引用（只读）。
    const EdgeRec& At(int64_t i) const
    {
        return recs_[i];
    }

private:
    /// 二分查找键位（**含墓碑** ⇒ 复活时能找回原位）
    /// @param[in] key 无向边的键。
    /// @return 记录下标；不存在 ⇒ -1。
    int64_t FindRaw(const EdgeKey& key) const
    {
        int64_t lo = 0;
        int64_t hi = recs_.Size() - 1;
        while (lo <= hi) {
            const int64_t mid = lo + ((hi - lo) / 2);
            const EdgeRec& r = recs_[mid];
            if (r.key == key) {
                return mid;
            }
            if (r.key < key) {
                lo = mid + 1;
            } else {
                hi = mid - 1;
            }
        }
        return -1;
    }

    xm::geom::GeomBuf<EdgeRec> recs_; ///< 记录数组（按 key 升序）
};

/**
 * @brief Lawson 边翻转：把三角剖分**就地**翻成 Delaunay 剖分。[INTERNAL]
 * @param[in,out] tris      三角形（就地修改；顶点下标指向 pts）。
 * @param[in]     pts       顶点坐标。
 * @param[out]    flipCount 翻转次数（成功时写入）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OOM 分配失败。
 * @note **为什么必须翻（根因）**：增量空腔法的空腔 = "外接圆含新点的三角形集合"，
 *       它只有在**插入前的剖分本身是 Delaunay 剖分**时才保证是**单个连通盘**且以
 *       新点为核 ⇒ 空腔边界才能成一条简单环 ⇒ 扇形化才合法。而**凸包扇形不是
 *       Delaunay 剖分**（扇形里可能出现极扁的三角形 ⇒ 外接圆巨大 ⇒ 把远处的
 *       三角形也"吃"进空腔）⇒ 空腔断成多块 ⇒ 边界贪心串接拼出一条假环 ⇒
 *       产出反向 / 重叠三角形 ⇒ 剖分非法（三角形数暴增、面积和远超凸包面积）。
 * @note **共圆不翻**：`incircle` 恰为 0（四点精确共圆）时保持原状 ⇒ 拓扑仍由
 *       插入顺序唯一确定（14 篇 §4.7 的确定性 tie-break 不受影响）；本函数**不**
 *       计入 `cocircularCount`（该计数的口径仍是"插入阶段检出的共圆事件"）。
 * @note **终止性**：合法翻转严格改进"排序后的角度序列"（Lawson 1977 的经典判据）
 *       ⇒ 翻转次数有限 ⇒ 必然终止。
 * @note 本函数是**实现手段**，不是公共契约 ⇒ 不出现在公共头里。
 */
XmStatus FlipToDelaunay(xm::geom::GeomBuf<Tri>& tris, const xm::geom::GeomBuf<XmPoint2>& pts,
                         int64_t* flipCount)
{
    /* 边 → 使用该边的三角形下标（内部边恰 2 个，边界边 1 个） */
    EdgeTable edgeTris;
    /* 待检查的边（工作表）：翻转后只需复查受影响的那几条边
     * （元素 = （边键，所属三角形号）；三角形号只用于建表，主循环不读它） */
    xm::geom::GeomBuf<EdgePair> work;
    for (int64_t ti = 0; ti < tris.Size(); ++ti) {
        const int64_t vs[3] = {tris[ti].a, tris[ti].b, tris[ti].c};
        for (int e = 0; e < 3; ++e) {
            const EdgeKey k = MakeEdgeKey(vs[e], vs[(e + 1) % 3]);
            EdgePair pr;
            pr.key = k;
            pr.tri = ti;
            const XmStatus st = work.PushBack(pr);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        }
    }
    /* 建表要"按（键，三角形号）升序"的数组 ⇒ 复制一份排序（**成员序 = 插入序** ⇒
     * 与 `std::map` 的 `push_back` 序一致 ⇒ 翻边结果逐位不变） */
    xm::geom::GeomBuf<EdgePair> sorted;
    XmStatus st = sorted.AssignFrom(work);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    xm::geom::SortBuf(sorted, [](const EdgePair& x, const EdgePair& y) { return x < y; });
    st = edgeTris.Build(sorted);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    int64_t flips = 0;
    int64_t head = 0;
    while (head < work.Size()) {
        const EdgeKey key = work[head].key;
        ++head;
        const int64_t rec = edgeTris.Find(key);
        if (rec < 0) {
            continue;
        }
        const EdgeRec& rr = edgeTris.At(rec);
        if (rr.count != 2) {
            continue;  /* 边界边（或非流形）不可翻 */
        }
        const int64_t t1 = rr.m0;
        const int64_t t2 = rr.m1;
        int64_t u = 0;
        int64_t v = 0;
        int64_t w = 0;
        int64_t u2 = 0;
        int64_t v2 = 0;
        int64_t w2 = 0;
        if (!DirectedEdgeOf(tris[t1], key, u, v, w) ||
            !DirectedEdgeOf(tris[t2], key, u2, v2, w2)) {
            continue;
        }
        if ((v2 != u) || (u2 != v)) {
            continue;  /* 两个三角形对共享边的定向不一致 ⇒ 非流形 ⇒ 不动 */
        }
        /* 翻转判据：w2 **严格**落在 circ(u,v,w) 内（(u,v,w) 逆时针 ⇒ 判据为正） */
        XmPredicateResult r = {};
        r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
        if (XmGeometry_InCircle(&pts[u], &pts[v], &pts[w], &pts[w2], &r) != XM_OK) {
            /* NOTE: 上层的指数守卫已排除该路径；此处保守停止翻转（保持现状），
             * 而不是给出一个未经验证的剖分。 */
            break;
        }
        if (r.sign != XM_GEOM_SIGN_POS) {
            continue;  /* 严格在内才翻；共圆（恰为 0）保持原状 */
        }
        /* 凸性：翻转后的两个三角形必须仍是逆时针（非凸四边形不可翻） */
        const Tri n1 = Tri{w, u, w2};
        const Tri n2 = Tri{w, w2, v};
        if ((SignedArea2(pts[n1.a], pts[n1.b], pts[n1.c]) <= 0.0) ||
            (SignedArea2(pts[n2.a], pts[n2.b], pts[n2.c]) <= 0.0)) {
            continue;
        }
        /* 就地替换两个三角形 */
        tris[t1] = n1;
        tris[t2] = n2;
        /* 维护边 → 三角形映射：共享边消失，新对角线出现，其余边的归属转移 */
        edgeTris.Erase(key);
        st = edgeTris.AddMember(MakeEdgeKey(w, w2), t1);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        st = edgeTris.AddMember(MakeEdgeKey(w, w2), t2);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        edgeTris.SetMember(MakeEdgeKey(u, w2), t2, t1);
        edgeTris.SetMember(MakeEdgeKey(v, w), t1, t2);
        ++flips;
        const EdgeKey k1 = MakeEdgeKey(u, w2);
        const EdgeKey k2 = MakeEdgeKey(w2, v);
        const EdgeKey k3 = MakeEdgeKey(v, w);
        const EdgeKey k4 = MakeEdgeKey(w, u);
        const EdgeKey k5 = MakeEdgeKey(w, w2);
        const EdgeKey added[5] = {k1, k2, k3, k4, k5};
        for (int i = 0; i < 5; ++i) {
            EdgePair pr;
            pr.key = added[i];
            pr.tri = t1;
            st = work.PushBack(pr);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        }
    }
    *flipCount = flips;
    return XM_OK;
}

/// 全部坐标的指数是否落在谓词的安全范围内
/// @note **零堆分配**：逐坐标判定（`ExponentInRange`）⇒ 不需要"先收集再批量检查"
///       的中间缓冲 ⇒ 指数守卫（**精度**闸门）不会叠上**内存**闸门。
bool ExponentsInRange2(const XmPoint2* points, int64_t count)
{
    for (int64_t i = 0; i < count; ++i) {
        if (!xm::geom::ExponentInRange(points[i].x) || !xm::geom::ExponentInRange(points[i].y)) {
            return false;
        }
    }
    return true;
}

/// 排序数组里某个键的出现次数（`std::map::count()` 的语义）
/// @param[in] keys 已升序排序的键数组。
/// @param[in] key  待计数的键。
/// @return 出现次数。
int64_t CountOccurrences(const xm::geom::GeomBuf<EdgeKey>& keys, const EdgeKey& key)
{
    if (keys.Size() == 0) {
        return 0;
    }
    const EdgeKey* const first = keys.Data();
    const EdgeKey* const last = first + keys.Size();
    const std::pair<const EdgeKey*, const EdgeKey*> range = std::equal_range(first, last, key);
    return static_cast<int64_t>(range.second - range.first);
}

}  // namespace

extern "C" {

XmStatus XmGeometry_DelaunayQuery(const XmPoint2* points, int64_t pointCount, int64_t* capacity)
{
    if ((points == nullptr) || (capacity == nullptr) || (pointCount < 0)) {
        return XM_BAD_PARAM;
    }
    /* 容量口径：平面 n 点 Delaunay 剖分的三角形数上界 = 2n − 5（欧拉公式：
     * 三角形数 = 2n − 2 − h，h ≥ 3 为凸包顶点数）；n < 3 时取 0。 */
    *capacity = (pointCount < 3) ? 0 : ((2 * pointCount) - 5);
    return XM_OK;
}

XmStatus XmGeometry_Delaunay(const XmPoint2* points, int64_t pointCount, int64_t* triangles,
                              int64_t capacity, XmTriMesh* out)
{
    if ((points == nullptr) || (triangles == nullptr) || (out == nullptr) || (pointCount < 0) ||
        (capacity < 0)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmTriMesh))) {
        return XM_BAD_PARAM;
    }

    /* ① 指数守卫：内接判定依赖谓词的算术前提 */
    if (!ExponentsInRange2(points, pointCount)) {
        return XM_PRECISION;
    }

    /* ② 按位型全序排序 + 位型去重（重复点先去掉） */
    xm::geom::GeomBuf<int64_t> sorted;
    xm::geom::GeomBuf<int64_t> uniq;
    XmStatus st = sorted.Reserve(pointCount);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t i = 0; i < pointCount; ++i) {
        st = sorted.PushBack(i);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
    }
    xm::geom::SortBuf(sorted, [points](int64_t a, int64_t b) {
        return xm::geom::Point2Less(points[a], points[b]);
    });
    st = uniq.Reserve(sorted.Size());
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t i = 0; i < sorted.Size(); ++i) {
        if ((i == 0) || !xm::geom::Point2Same(points[sorted[i]], points[sorted[i - 1]])) {
            st = uniq.PushBack(sorted[i]);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        }
    }
    const int64_t n = uniq.Size();

    /* ③ 退化输入：点数 < 3 ⇒ 空剖分（语义明确，不崩溃） */
    if (n < 3) {
        out->vertexCount = pointCount;
        out->triangleCount = 0;
        out->cocircularCount = 0;
        out->minAngleRad = 0.0;
        out->maxRadiusRatio = 0.0;
        out->exact = 1;
        return XM_OK;
    }

    /* ④ 凸包（顶点 CCW）⇒ 初始扇形三角化；全共线 ⇒ 无三角形 */
    xm::geom::GeomBuf<XmPoint2> pts;
    st = pts.ResizeNoInit(n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t i = 0; i < n; ++i) {
        pts[i] = points[uniq[i]];
    }
    /* NOTE: 凸包索引缓冲**必须按容量定容**（`Resize` 而非仅 `Reserve`）——
     * `XmGeometry_ConvexHull` 是"调用方给裸指针、库方回填"的契约，它只写
     * `hull.vertexCount` 个元素、**不会**去改调用方缓冲的元素个数 ⇒ 若这里只
     * 预留容量，缓冲的元素个数恒为 0，随后 `hullIdx[0]` 这类下标访问就是
     * **越界**（`operator[]` 要求 index < 元素个数）⇒ 未优化构建（Dev 构型）下
     * libstdc++ 的 `_GLIBCXX_ASSERTIONS` 会当场 abort，优化构建下则是静默的
     * 越界读（本层的实际事故：rev2 修的就是它）。 */
    xm::geom::GeomBuf<int64_t> hullIdx;
    st = hullIdx.Resize(n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    XmConvexHull hull = {};
    hull.structSize = static_cast<uint32_t>(sizeof(XmConvexHull));
    hull.includeCollinear = 0;
    const XmStatus hst =
        XmGeometry_ConvexHull(pts.Data(), n, hullIdx.Data(), n, &hull);
    if (hst != XM_OK) {
        return hst;
    }
    if ((hull.dimension < 2) || (hull.vertexCount < 3)) {
        out->vertexCount = pointCount;
        out->triangleCount = 0;
        out->cocircularCount = 0;
        out->minAngleRad = 0.0;
        out->maxRadiusRatio = 0.0;
        out->exact = 1;
        return XM_OK;
    }

    xm::geom::GeomBuf<Tri> tris;
    st = tris.Reserve(2 * n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    const int64_t h = hull.vertexCount;
    for (int64_t i = 1; (i + 1) < h; ++i) {
        st = tris.PushBack(Tri{hullIdx[0], hullIdx[i], hullIdx[i + 1]});
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
    }
    /* ★ 根因修复：初始的**凸包扇形不是 Delaunay 剖分** ⇒ 增量空腔法的空腔会断成
     * 多块 ⇒ 边界贪心串接拼出假环 ⇒ 产出反向 / 重叠三角形 ⇒ 剖分非法（三角形数
     * 暴增到 ~49n，而几何上界是 2n−2−h）。故先把扇形**翻成 Delaunay 剖分**
     * （Lawson 边翻转）⇒ 此后每次插入的空腔都是单个连通盘（实测 77 组点集零例外）。
     * 翻转用本层的鲁棒 `incircle` ⇒ 近共圆输入不会被浮点噪声误判（14 篇 §4.1）。 */
    int64_t flips = 0;
    st = FlipToDelaunay(tris, pts, &flips);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }

    /* ⑤ 内部点逐个插入（插入顺序 = 位型全序 ⇒ 确定性） */
    int64_t cocircular = 0;
    bool exactAll = true;
    xm::geom::GeomBuf<char> onHull;
    st = onHull.Resize(n);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    for (int64_t i = 0; i < h; ++i) {
        onHull[hullIdx[i]] = 1;
    }

    xm::geom::GeomBuf<int64_t> cavity;
    xm::geom::GeomBuf<Edge> boundary;
    xm::geom::GeomBuf<EdgeKey> edgeKeys;
    xm::geom::GeomBuf<char> triInCavity;
    xm::geom::GeomBuf<char> edgeUsed;
    xm::geom::GeomBuf<Edge> ring;
    xm::geom::GeomBuf<Tri> newTris;
    xm::geom::GeomBuf<Tri> kept;

    for (int64_t pi = 0; pi < n; ++pi) {
        if (onHull[pi] != 0) {
            continue;
        }
        const XmPoint2& p = pts[pi];

        /* ⑤a 空腔：外接圆（闭圆盘）包含 p 的全部三角形 */
        cavity.Clear();
        edgeKeys.Clear();
        for (int64_t ti = 0; ti < tris.Size(); ++ti) {
            const Tri& t = tris[ti];
            XmPredicateResult r = {};
            r.structSize = static_cast<uint32_t>(sizeof(XmPredicateResult));
            if (XmGeometry_InCircle(&pts[t.a], &pts[t.b], &pts[t.c], &p, &r) != XM_OK) {
                return XM_PRECISION;
            }
            if (r.cert == XM_CERT_INCONCLUSIVE) {
                /* 不可判定 ⇒ 保守：不算进空腔，并把"全部判定为精确"这一承诺撤下 */
                exactAll = false;
                continue;
            }
            if (r.sign == XM_GEOM_SIGN_ZERO) {
                /* 共圆退化：按**闭**圆盘处理（并入空腔）⇒ 拓扑由插入顺序确定 */
                ++cocircular;
                exactAll = false;
            } else if (r.sign == XM_GEOM_SIGN_NEG) {
                continue;  // 在圆外 ⇒ 不在空腔
            }
            st = cavity.PushBack(ti);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            const int64_t vs[3] = {t.a, t.b, t.c};
            for (int e = 0; e < 3; ++e) {
                st = edgeKeys.PushBack(MakeEdgeKey(vs[e], vs[(e + 1) % 3]));
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
        }
        if (cavity.Size() == 0) {
            /* 理论上不会发生（内部点必在某个三角形内 ⇒ 该三角形的外接圆含它）；
             * 真发生时保守地跳过该点，并把"精确"承诺撤下。 */
            exactAll = false;
            continue;
        }
        /* 边键的**出现次数** = 该边被多少个空腔三角形使用（`std::map` 计数的
         * 排序数组口径 ⇒ 零堆分配 ⇒ 分配失败不可达） */
        xm::geom::SortBuf(edgeKeys, [](const EdgeKey& x, const EdgeKey& y) { return x < y; });

        /* ⑤b 空腔边界：只被一个空腔三角形使用的边 */
        boundary.Clear();
        st = triInCavity.Resize(tris.Size());
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        for (int64_t ci = 0; ci < cavity.Size(); ++ci) {
            const int64_t ti = cavity[ci];
            triInCavity[ti] = 1;
            const Tri& t = tris[ti];
            const int64_t vs[3] = {t.a, t.b, t.c};
            for (int e = 0; e < 3; ++e) {
                const EdgeKey key = MakeEdgeKey(vs[e], vs[(e + 1) % 3]);
                if (CountOccurrences(edgeKeys, key) == 1) {
                    st = boundary.PushBack(Edge{vs[e], vs[(e + 1) % 3]});
                    if (!XM_SUCCEEDED(st)) {
                        return st;
                    }
                }
            }
        }
        if (boundary.Size() == 0) {
            exactAll = false;
            continue;
        }

        /* ⑤c 边界成环（可能有多个环 ⇒ 空腔"夹扁"）：按起点排序后贪心串接 */
        xm::geom::SortBuf(boundary, [](const Edge& x, const Edge& y) {
            if (x.u != y.u) {
                return x.u < y.u;
            }
            return x.v < y.v;
        });
        st = edgeUsed.Resize(boundary.Size());
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        ring.Clear();
        newTris.Clear();
        for (int64_t start = 0; start < boundary.Size(); ++start) {
            if (edgeUsed[start] != 0) {
                continue;
            }
            ring.Clear();
            int64_t cur = start;
            while ((edgeUsed[cur] == 0) && (ring.Size() <= boundary.Size())) {
                edgeUsed[cur] = 1;
                st = ring.PushBack(boundary[cur]);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
                const int64_t endV = boundary[cur].v;
                int64_t next = boundary.Size();
                for (int64_t k = 0; k < boundary.Size(); ++k) {
                    if ((edgeUsed[k] == 0) && (boundary[k].u == endV)) {
                        next = k;
                        break;
                    }
                }
                if (next == boundary.Size()) {
                    break;
                }
                cur = next;
            }
            /* 环上的每条边都与新点构成一个三角形（新点在边界的内侧 ⇒ 保持 CCW） */
            for (int64_t k = 0; k < ring.Size(); ++k) {
                st = newTris.PushBack(Tri{pi, ring[k].u, ring[k].v});
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
        }

        /* ⑤d 移除空腔三角形，再挂上新点扇形 */
        kept.Clear();
        for (int64_t ti = 0; ti < triInCavity.Size(); ++ti) {
            if (triInCavity[ti] == 0) {
                st = kept.PushBack(tris[ti]);
                if (!XM_SUCCEEDED(st)) {
                    return st;
                }
            }
        }
        for (int64_t k = 0; k < newTris.Size(); ++k) {
            st = kept.PushBack(newTris[k]);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        }
        tris.Swap(kept);
    }

    /* ⑥ 质量量（**近似构造值**；角度值改调 L7 的 `XmSpecial_Atan2` —— 28 篇 D-25） */
    double maxCos = -1.0;
    double maxCosSin = 0.0;
    double maxCosCos = 1.0;
    double maxRatio = 0.0;
    for (int64_t ti = 0; ti < tris.Size(); ++ti) {
        const Tri& t = tris[ti];
        const XmPoint2& a = pts[t.a];
        const XmPoint2& b = pts[t.b];
        const XmPoint2& c = pts[t.c];
        const double ux = b.x - a.x;
        const double uy = b.y - a.y;
        const double vx = c.x - a.x;
        const double vy = c.y - a.y;
        const double wx = c.x - b.x;
        const double wy = c.y - b.y;
        const double lu = std::sqrt((ux * ux) + (uy * uy));
        const double lv = std::sqrt((vx * vx) + (vy * vy));
        const double lw = std::sqrt((wx * wx) + (wy * wy));
        const double cr = (ux * vy) - (uy * vx);
        /* 三个顶点的角：cos = 点积 / (|u||v|)，sin = |叉积| / (|u||v|) */
        const double pairs[3][6] = {{ux, uy, vx, vy, lu, lv},
                                    {-ux, -uy, wx, wy, lu, lw},
                                    {-vx, -vy, wx, wy, lv, lw}};
        for (int k = 0; k < 3; ++k) {
            const double px = pairs[k][0];
            const double py = pairs[k][1];
            const double qx = pairs[k][2];
            const double qy = pairs[k][3];
            const double den = pairs[k][4] * pairs[k][5];
            if (!(den > 0.0)) {
                continue;
            }
            const double cosv = ((px * qx) + (py * qy)) / den;
            if (cosv > maxCos) {
                maxCos = cosv;
                maxCosSin = std::fabs(cr) / den;
                maxCosCos = cosv;
            }
        }
        /* 外接圆半径 / 最短边（退化三角形跳过：外接圆无定义） */
        if ((cr != 0.0) && (lu > 0.0) && (lv > 0.0) && (lw > 0.0)) {
            const double radius = (lu * lv * lw) / (2.0 * std::fabs(cr));
            const double shortest = std::fmin(lu, std::fmin(lv, lw));
            const double ratio = radius / shortest;
            if (ratio > maxRatio) {
                maxRatio = ratio;
            }
        }
    }

    /* ⑦ 容量检查（失败不写出参；仅 XM_OVERFLOW 写需求数） */
    const int64_t need = tris.Size();
    if (capacity < need) {
        out->triangleCount = need;
        return XM_OVERFLOW;
    }

    for (int64_t i = 0; i < need; ++i) {
        const Tri& t = tris[i];
        triangles[(3 * i) + 0] = uniq[t.a];
        triangles[(3 * i) + 1] = uniq[t.b];
        triangles[(3 * i) + 2] = uniq[t.c];
    }
    out->vertexCount = pointCount;
    out->triangleCount = need;
    out->cocircularCount = cocircular;
    /* 最小内角：角度值由 L7 的 atan2 给出（28 篇 D-25 ⇒ 层内不另造超越函数）。
     * 失败（XM_OK 之外）时该量**不可得** ⇒ 记 0，与"无三角形 ⇒ 无内角"同义。 */
    double minAngle = 0.0;
    if (maxCos > -1.0) {
        XmErrBound angleErr = {};
        if (XmSpecial_Atan2(maxCosSin, maxCosCos, &minAngle, &angleErr) != XM_OK) {
            minAngle = 0.0;
        }
    }
    out->minAngleRad = minAngle;
    out->maxRadiusRatio = maxRatio;
    out->exact = exactAll ? 1u : 0u;
    return XM_OK;
}

}  // extern "C"
