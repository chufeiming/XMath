/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Bounding.cpp
 *  模块:   geometry（L10 计算几何） / shape（组合结构）
 *  职责:   AABB、最小包围球（Welzl 支撑集）、PCA 方向 OBB 的实现
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **三个包围体承诺的强度各不相同，不可混为一谈**（`txt/XMath/
 *      14_L10计算几何设计.md §4.8`）：AABB 是**精确**的（逐分量取极值，无算术
 *      误差）；最小包围球是**精确最小**（Welzl 支撑集算法）；OBB 只是 **PCA 方向
 *      近似**，**明确不承诺最小体积**。
 *
 *      **最小包围球必须处理"支撑集"的各种形态**（14 篇 §4.8）：支撑集退化为
 *      1 点（半径 0）、2 点（直径）、3 点（三角形的外接圆盘，且**三角形为钝角时
 *      最小球由 2 点支撑**——过三点的圆不是最小球）、4 点（四面体的外接球）；
 *      **3 点情形若三角形为钝角是最小球由 2 点支撑**（经典 bug 点，不是优化项）。
 *
 *      **随机化必须换成定种子伪随机置换**（14 篇 §4.8）：Welzl 的期望复杂度依赖
 *      随机化，但真随机会破坏"位级可复现"承诺（03 篇 §6.1）⇒ 本层用**固定种子
 *      的确定性伪随机置换**替代 ⇒ 期望复杂度同阶，而结果逐位可复现。
 *
 *      **OBB 的特征分解自建（Jacobi）**：Linalg 的 `SymEigen` 本轮仍是未实现桩
 *      （`include/XMath/Linalg/Eigen.h`）⇒ 本层自建 3×3 对称阵的 Jacobi 迭代，
 *      **只用四则与 sqrt**（不引入超越函数），且**逐位确定**（同一输入同一结果）。
 *
 *      **层内临时缓冲走 Core 的分配原语**（28 篇 D-45 ③；25 篇 §3）：最小包围球的
 *      支撑集搜索需要一块**与点数成正比**的工作副本（Welzl 的置换输入）⇒ 分配量
 *      由**调用方**决定 ⇒ 无可证上界 ⇒ 不能走"有界分配"路线。本仓以
 *      `-fno-exceptions` 构建 ⇒ `std::vector` 分配失败会 `std::terminate`
 *      （**进程终止**）而不是返回 `XM_OOM` ⇒ 故改走 `XmMem_Alloc` 并**显式判
 *      NULL** ⇒ 失败返回 `XM_OOM` 且**不写任何出参**（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/bounding（公共契约面）、geometry/predicate（XmPoint3）、
 *          geometry/internal/expansion（单位舍入）、geometry/internal/alloc
 *          （层内临时缓冲：经 Core 分配原语申请，分配失败 ⇒ XM_OOM）
 *  导出:   XmGeometry_Aabb、XmGeometry_MinEnclosingSphere、XmGeometry_Obb
 *  不变量: ① 失败路径不写出参（22 篇 §3.1）；② 成功路径 err 恒被写入；
 *          ③ 最小包围球的半径恒 >= 0；④ OBB 的 axes 恒为正交行向量（行主序 3x3）
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  动态内存归口：Welzl 的工作副本改走 Core 的分配原语
 *                       （`XmMem_Alloc` + 判 NULL）⇒ 分配失败返回 XM_OOM，**不**
 *                       进程终止（28 篇 D-45 ③；25 篇 §3）
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 包围体）
 *============================================================================*/
#include "XMath/Geometry/Bounding.h"

#include "Geometry/Internal/XmI_Alloc.h"
#include "Geometry/Internal/XmI_Expansion.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

/// 球（内部表示：半径用**平方**⇒ 比较与判定不必开方）
struct Ball {
    XmPoint3 c;  ///< 球心
    double r2;   ///< 半径的平方（>= 0）
};

/// 单位舍入（E1 舍入因子）
constexpr double kUnit = xm::geom::kUnitRoundoff;

/// "在球内"的相对容差（浮点下的判定容差；**不是**容差实体，只是数值比较的余量）
constexpr double kInsideEps = 1.0e-12;

/// 两点的直径球
Ball DiameterBall(const XmPoint3& a, const XmPoint3& b)
{
    Ball out;
    out.c.x = 0.5 * (a.x + b.x);
    out.c.y = 0.5 * (a.y + b.y);
    out.c.z = 0.5 * (a.z + b.z);
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    const double dz = a.z - b.z;
    out.r2 = 0.25 * ((dx * dx) + (dy * dy) + (dz * dz));
    return out;
}

/// 点是否在球内（含相对容差）
bool BallContains(const Ball& b, const XmPoint3& p)
{
    const double dx = p.x - b.c.x;
    const double dy = p.y - b.c.y;
    const double dz = p.z - b.c.z;
    const double d2 = (dx * dx) + (dy * dy) + (dz * dz);
    if (d2 <= b.r2) {
        return true;
    }
    const double scale = (b.r2 > d2) ? b.r2 : d2;
    return d2 <= b.r2 + (kInsideEps * scale);
}

/// 三点支撑的最小球：三角形为钝角（或直角）时 ⇒ 由最长边的**直径**支撑
Ball BallOfThree(const XmPoint3* r)
{
    /* ① 先试三对直径球：若某一对的直径球已含第三点 ⇒ 三角形为钝角/直角 */
    for (int i = 0; i < 3; ++i) {
        for (int j = (i + 1); j < 3; ++j) {
            const int k = 3 - i - j;
            const Ball b = DiameterBall(r[i], r[j]);
            if (BallContains(b, r[k])) {
                return b;
            }
        }
    }
    /* ② 否则是锐角三角形 ⇒ 最小球 = 三角形所在平面内的**外接圆盘** */
    const XmPoint3& a = r[0];
    const double ux = r[1].x - a.x;
    const double uy = r[1].y - a.y;
    const double uz = r[1].z - a.z;
    const double vx = r[2].x - a.x;
    const double vy = r[2].y - a.y;
    const double vz = r[2].z - a.z;
    double nx = (uy * vz) - (uz * vy);
    double ny = (uz * vx) - (ux * vz);
    double nz = (ux * vy) - (uy * vx);
    const double nl = std::sqrt((nx * nx) + (ny * ny) + (nz * nz));
    if (!(nl > 0.0)) {
        return DiameterBall(r[0], r[1]);
    }
    nx /= nl;
    ny /= nl;
    nz /= nl;
    /* 平面内正交基：e1 = u/|u|，e2 = n×e1 */
    const double ul = std::sqrt((ux * ux) + (uy * uy) + (uz * uz));
    if (!(ul > 0.0)) {
        return DiameterBall(r[0], r[1]);
    }
    const double e1x = ux / ul;
    const double e1y = uy / ul;
    const double e1z = uz / ul;
    const double e2x = (ny * e1z) - (nz * e1y);
    const double e2y = (nz * e1x) - (nx * e1z);
    const double e2z = (nx * e1y) - (ny * e1x);
    /* 平面内 2D 坐标（以 a 为原点） */
    const double p2x = 0.0;
    const double p2y = 0.0;
    const double q2x = ((vx * e1x) + (vy * e1y) + (vz * e1z));
    const double q2y = ((vx * e2x) + (vy * e2y) + (vz * e2z));
    const double d = (2.0 * ((p2x * q2y) - (p2y * q2x)));
    if (d == 0.0) {
        return DiameterBall(r[0], r[1]);
    }
    const double s1 = ((q2y * ((p2x * p2x) + (p2y * p2y))) -
                       (p2y * ((q2x * q2x) + (q2y * q2y)))) / d;
    const double s2 = ((p2x * ((q2x * q2x) + (q2y * q2y))) -
                       (q2x * ((p2x * p2x) + (p2y * p2y)))) / d;
    Ball out;
    out.c.x = a.x + (s1 * e1x) + (s2 * e2x);
    out.c.y = a.y + (s1 * e1y) + (s2 * e2y);
    out.c.z = a.z + (s1 * e1z) + (s2 * e2z);
    const double dx = a.x - out.c.x;
    const double dy = a.y - out.c.y;
    const double dz = a.z - out.c.z;
    out.r2 = (dx * dx) + (dy * dy) + (dz * dz);
    return out;
}

/// 四点支撑的最小球：先试更小的支撑集，再算四面体外接球
Ball BallOfFour(const XmPoint3* r)
{
    /* ① 两点支撑：若某对的直径球含其余两点 ⇒ 它就是最小球 */
    for (int i = 0; i < 4; ++i) {
        for (int j = (i + 1); j < 4; ++j) {
            const Ball b = DiameterBall(r[i], r[j]);
            bool all = true;
            for (int k = 0; k < 4; ++k) {
                if ((k != i) && (k != j) && !BallContains(b, r[k])) {
                    all = false;
                }
            }
            if (all) {
                return b;
            }
        }
    }
    /* ② 三点支撑 */
    for (int i = 0; i < 4; ++i) {
        for (int j = (i + 1); j < 4; ++j) {
            for (int k = (j + 1); k < 4; ++k) {
                const XmPoint3 tri[3] = {r[i], r[j], r[k]};
                const Ball b = BallOfThree(tri);
                bool all = true;
                for (int m = 0; m < 4; ++m) {
                    if ((m != i) && (m != j) && (m != k) && !BallContains(b, r[m])) {
                        all = false;
                    }
                }
                if (all) {
                    return b;
                }
            }
        }
    }
    /* ③ 四面体外接球：解 2(a−d)·o = |a|² − |d|² 的 3×3 方程组（克拉默法则） */
    const double m[3][3] = {{2.0 * (r[0].x - r[3].x), 2.0 * (r[0].y - r[3].y),
                             2.0 * (r[0].z - r[3].z)},
                            {2.0 * (r[1].x - r[3].x), 2.0 * (r[1].y - r[3].y),
                             2.0 * (r[1].z - r[3].z)},
                            {2.0 * (r[2].x - r[3].x), 2.0 * (r[2].y - r[3].y),
                             2.0 * (r[2].z - r[3].z)}};
    const double n0 = (r[0].x * r[0].x) + (r[0].y * r[0].y) + (r[0].z * r[0].z) -
                      ((r[3].x * r[3].x) + (r[3].y * r[3].y) + (r[3].z * r[3].z));
    const double n1 = (r[1].x * r[1].x) + (r[1].y * r[1].y) + (r[1].z * r[1].z) -
                      ((r[3].x * r[3].x) + (r[3].y * r[3].y) + (r[3].z * r[3].z));
    const double n2 = (r[2].x * r[2].x) + (r[2].y * r[2].y) + (r[2].z * r[2].z) -
                      ((r[3].x * r[3].x) + (r[3].y * r[3].y) + (r[3].z * r[3].z));
    const double det = (m[0][0] * ((m[1][1] * m[2][2]) - (m[1][2] * m[2][1]))) -
                       (m[0][1] * ((m[1][0] * m[2][2]) - (m[1][2] * m[2][0]))) +
                       (m[0][2] * ((m[1][0] * m[2][1]) - (m[1][1] * m[2][0])));
    if (det == 0.0) {
        /* 四点共面（退化四面体）⇒ 退回三点支撑 */
        const XmPoint3 tri[3] = {r[0], r[1], r[2]};
        return BallOfThree(tri);
    }
    double sol[3] = {0.0, 0.0, 0.0};
    for (int col = 0; col < 3; ++col) {
        double mm[3][3];
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                mm[i][j] = m[i][j];
            }
        }
        mm[0][col] = n0;
        mm[1][col] = n1;
        mm[2][col] = n2;
        const double d = (mm[0][0] * ((mm[1][1] * mm[2][2]) - (mm[1][2] * mm[2][1]))) -
                         (mm[0][1] * ((mm[1][0] * mm[2][2]) - (mm[1][2] * mm[2][0]))) +
                         (mm[0][2] * ((mm[1][0] * mm[2][1]) - (mm[1][1] * mm[2][0])));
        sol[col] = d / det;
    }
    Ball out;
    out.c.x = sol[0];
    out.c.y = sol[1];
    out.c.z = sol[2];
    const double dx = r[0].x - out.c.x;
    const double dy = r[0].y - out.c.y;
    const double dz = r[0].z - out.c.z;
    out.r2 = (dx * dx) + (dy * dy) + (dz * dz);
    return out;
}

/// 支撑集（1..4 点）的最小球
Ball MinBallOfSupport(const XmPoint3* r, int k)
{
    if (k <= 0) {
        Ball b;
        b.c.x = 0.0;
        b.c.y = 0.0;
        b.c.z = 0.0;
        b.r2 = 0.0;
        return b;
    }
    if (k == 1) {
        Ball b;
        b.c = r[0];
        b.r2 = 0.0;
        return b;
    }
    if (k == 2) {
        return DiameterBall(r[0], r[1]);
    }
    if (k == 3) {
        return BallOfThree(r);
    }
    return BallOfFour(r);
}

/// Welzl 递归（支撑集至多 4 点 ⇒ 3D 最小包围球的支撑集上界）
Ball WelzlRec(const XmPoint3* p, int n, int i, XmPoint3* support, int supportCount)
{
    if ((i == n) || (supportCount == 4)) {
        return MinBallOfSupport(support, supportCount);
    }
    const Ball d = WelzlRec(p, n, i + 1, support, supportCount);
    if (BallContains(d, p[i])) {
        return d;
    }
    support[supportCount] = p[i];
    return WelzlRec(p, n, i + 1, support, supportCount + 1);
}

/// 固定种子的确定性伪随机置换（splitmix64）：替代真随机 ⇒ 结果逐位可复现
void DeterministicShuffle(XmPoint3* pts, int64_t n)
{
    uint64_t state = 0x5EED10A7ULL;
    for (int64_t i = (n - 1); i > 0; --i) {
        state += 0x9E3779B97F4A7C15ULL;
        uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        z ^= z >> 31;
        const int64_t j = static_cast<int64_t>(z % static_cast<uint64_t>(i + 1));
        const XmPoint3 tmp = pts[i];
        pts[i] = pts[j];
        pts[j] = tmp;
    }
}

/// 3×3 对称阵的 Jacobi 特征分解（只用四则与 sqrt；逐位确定）
/// @param[in]  a       对称阵（3×3，行主序）
/// @param[out] vectors 特征向量（**列**为特征向量；行主序 3×3）
/// @param[out] values  特征值（与列对应）
void JacobiEigen(const double a[3][3], double vectors[3][3], double values[3])
{
    double m[3][3];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            m[i][j] = a[i][j];
        }
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            vectors[i][j] = ((i == j) ? 1.0 : 0.0);
        }
    }
    for (int sweep = 0; sweep < 64; ++sweep) {
        /* 选绝对值最大的非对角元 */
        double off = 0.0;
        int p = 0;
        int q = 1;
        for (int i = 0; i < 3; ++i) {
            for (int j = (i + 1); j < 3; ++j) {
                const double v = std::fabs(m[i][j]);
                if (v > off) {
                    off = v;
                    p = i;
                    q = j;
                }
            }
        }
        double diagMax = 0.0;
        for (int i = 0; i < 3; ++i) {
            diagMax = std::fmax(diagMax, std::fabs(m[i][i]));
        }
        if (off <= (1.0e-18 * (diagMax + off))) {
            break;
        }
        /* 旋转参数：t = sign(θ)/(|θ| + sqrt(1+θ²))，θ = (a_qq − a_pp)/(2 a_pq)
         * ⇒ 只需 sqrt（不用 atan2） */
        const double apq = m[p][q];
        const double theta = (m[q][q] - m[p][p]) / (2.0 * apq);
        const double root = std::sqrt(1.0 + (theta * theta));
        const double t = (theta >= 0.0) ? (1.0 / (theta + root)) : (-1.0 / ((-theta) + root));
        const double c = 1.0 / std::sqrt(1.0 + (t * t));
        const double s = t * c;
        /* 更新对称阵：A ← Jᵀ A J */
        for (int k = 0; k < 3; ++k) {
            const double akp = m[k][p];
            const double akq = m[k][q];
            m[k][p] = (c * akp) - (s * akq);
            m[k][q] = (s * akp) + (c * akq);
        }
        for (int k = 0; k < 3; ++k) {
            const double apk = m[p][k];
            const double aqk = m[q][k];
            m[p][k] = (c * apk) - (s * aqk);
            m[q][k] = (s * apk) + (c * aqk);
        }
        /* 累积旋转：V ← V J */
        for (int k = 0; k < 3; ++k) {
            const double vkp = vectors[k][p];
            const double vkq = vectors[k][q];
            vectors[k][p] = (c * vkp) - (s * vkq);
            vectors[k][q] = (s * vkp) + (c * vkq);
        }
    }
    for (int i = 0; i < 3; ++i) {
        values[i] = m[i][i];
    }
}

}  // namespace

extern "C" {

XmStatus XmGeometry_Aabb(const XmPoint3* points, int64_t pointCount, XmAabb* out, XmErrBound* err)
{
    if ((points == nullptr) || (out == nullptr) || (err == nullptr) || (pointCount < 0)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmAabb))) {
        return XM_BAD_PARAM;
    }
    for (int64_t i = 0; i < pointCount; ++i) {
        if (!Xm_IsFinite(points[i].x) || !Xm_IsFinite(points[i].y) || !Xm_IsFinite(points[i].z)) {
            return XM_BAD_PARAM;
        }
    }
    if (pointCount == 0) {
        /* 空盒约定：lo > hi（+DBL_MAX / −DBL_MAX）+ empty 标志 */
        for (int k = 0; k < 3; ++k) {
            out->lo[k] = std::numeric_limits<double>::max();
            out->hi[k] = -std::numeric_limits<double>::max();
        }
        out->empty = 1;
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }
    double lo[3] = {points[0].x, points[0].y, points[0].z};
    double hi[3] = {points[0].x, points[0].y, points[0].z};
    for (int64_t i = 1; i < pointCount; ++i) {
        const double v[3] = {points[i].x, points[i].y, points[i].z};
        for (int k = 0; k < 3; ++k) {
            if (v[k] < lo[k]) {
                lo[k] = v[k];
            }
            if (v[k] > hi[k]) {
                hi[k] = v[k];
            }
        }
    }
    for (int k = 0; k < 3; ++k) {
        out->lo[k] = lo[k];
        out->hi[k] = hi[k];
    }
    out->empty = 0;
    /* AABB 是**精确**的：逐分量取输入坐标的极值，无算术运算 ⇒ err 恒为 {0,0} */
    err->abs = 0.0;
    err->rel = 0.0;
    return XM_OK;
}

XmStatus XmGeometry_MinEnclosingSphere(const XmPoint3* points, int64_t pointCount, XmSphere* out,
                                        XmErrBound* err)
{
    if ((points == nullptr) || (out == nullptr) || (err == nullptr) || (pointCount < 0)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmSphere))) {
        return XM_BAD_PARAM;
    }
    for (int64_t i = 0; i < pointCount; ++i) {
        if (!Xm_IsFinite(points[i].x) || !Xm_IsFinite(points[i].y) || !Xm_IsFinite(points[i].z)) {
            return XM_BAD_PARAM;
        }
    }
    if (pointCount == 0) {
        /* 空点集 ⇒ 退化为原点处半径 0 的点球（语义明确，不崩溃） */
        for (int k = 0; k < 3; ++k) {
            out->center[k] = 0.0;
        }
        out->radius = 0.0;
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }
    xm::geom::GeomBuf<XmPoint3> work;
    XmStatus st = work.ResizeNoInit(pointCount);
    if (!XM_SUCCEEDED(st)) {
        /* 分配失败必须被处理（25 篇 §3）：报 XM_OOM，**不**让进程终止；
         * 失败路径**不写任何出参**（22 篇 §3.1）。 */
        return st;
    }
    for (int64_t i = 0; i < pointCount; ++i) {
        work[i] = points[i];
    }
    DeterministicShuffle(work.Data(), static_cast<int64_t>(work.Size()));
    XmPoint3 support[4] = {};
    const Ball b = WelzlRec(work.Data(), static_cast<int>(work.Size()), 0, support, 0);
    const double radius = std::sqrt(b.r2);
    out->center[0] = b.c.x;
    out->center[1] = b.c.y;
    out->center[2] = b.c.z;
    out->radius = (radius > 0.0) ? radius : 0.0;
    /* 误差界：覆盖 E1 舍入与 E2 消去（线性解的放大）⇒ 按坐标尺度给出绝对上界；
     * 支撑集判定用相对容差 kInsideEps ⇒ 其不确定度按同一量级计入。 */
    double scale = 0.0;
    for (int64_t i = 0; i < pointCount; ++i) {
        scale = std::fmax(scale, std::fabs(points[i].x - b.c.x));
        scale = std::fmax(scale, std::fabs(points[i].y - b.c.y));
        scale = std::fmax(scale, std::fabs(points[i].z - b.c.z));
    }
    err->abs = (16.0 * kUnit * (scale + out->radius)) + (kInsideEps * out->radius);
    err->rel = 0.0;
    return XM_OK;
}

XmStatus XmGeometry_Obb(const XmPoint3* points, int64_t pointCount, XmObb* out, XmErrBound* err)
{
    if ((points == nullptr) || (out == nullptr) || (err == nullptr) || (pointCount < 0)) {
        return XM_BAD_PARAM;
    }
    if (out->structSize != static_cast<uint32_t>(sizeof(XmObb))) {
        return XM_BAD_PARAM;
    }
    for (int64_t i = 0; i < pointCount; ++i) {
        if (!Xm_IsFinite(points[i].x) || !Xm_IsFinite(points[i].y) || !Xm_IsFinite(points[i].z)) {
            return XM_BAD_PARAM;
        }
    }
    if (pointCount == 0) {
        /* 空点集 ⇒ 退化为原点处零半长的 OBB（语义明确，不崩溃） */
        for (int k = 0; k < 3; ++k) {
            out->center[k] = 0.0;
        }
        for (int k = 0; k < 9; ++k) {
            out->axes[k] = 0.0;
        }
        out->axes[0] = 1.0;
        out->axes[4] = 1.0;
        out->axes[8] = 1.0;
        for (int k = 0; k < 3; ++k) {
            out->halfExtents[k] = 0.0;
        }
        err->abs = 0.0;
        err->rel = 0.0;
        return XM_OK;
    }

    /* ① 质心与协方差（除以 n ⇒ 只影响特征值的尺度，不影响方向） */
    double mean[3] = {0.0, 0.0, 0.0};
    for (int64_t i = 0; i < pointCount; ++i) {
        mean[0] += points[i].x;
        mean[1] += points[i].y;
        mean[2] += points[i].z;
    }
    mean[0] /= static_cast<double>(pointCount);
    mean[1] /= static_cast<double>(pointCount);
    mean[2] /= static_cast<double>(pointCount);
    double cov[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    for (int64_t i = 0; i < pointCount; ++i) {
        const double d[3] = {points[i].x - mean[0], points[i].y - mean[1], points[i].z - mean[2]};
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                cov[r][c] += d[r] * d[c];
            }
        }
    }
    const double invN = 1.0 / static_cast<double>(pointCount);
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            cov[r][c] *= invN;
        }
    }

    /* ② Jacobi 特征分解（自建；逐位确定） */
    double vectors[3][3];
    double values[3];
    JacobiEigen(cov, vectors, values);
    /* 按特征值降序排序（相等时按原下标 ⇒ 稳定） */
    int order[3] = {0, 1, 2};
    for (int i = 0; i < 3; ++i) {
        for (int j = (i + 1); j < 3; ++j) {
            if (values[order[j]] > values[order[i]]) {
                const int t = order[i];
                order[i] = order[j];
                order[j] = t;
            }
        }
    }
    double axis[3][3];
    for (int i = 0; i < 3; ++i) {
        for (int k = 0; k < 3; ++k) {
            axis[i][k] = vectors[k][order[i]];
        }
    }
    double lambda[3] = {values[order[0]], values[order[1]], values[order[2]]};

    /* ③ 符号归一：每个轴取"最大分量取正"（不依赖任意基的选择） */
    for (int i = 0; i < 3; ++i) {
        int best = 0;
        for (int k = 1; k < 3; ++k) {
            if (std::fabs(axis[i][k]) > std::fabs(axis[i][best])) {
                best = k;
            }
        }
        if (axis[i][best] < 0.0) {
            for (int k = 0; k < 3; ++k) {
                axis[i][k] = -axis[i][k];
            }
        }
    }

    /* ④ 秩不足的补齐规则：第三特征值相对第一特征值可忽略 ⇒ 第三轴方向不确定 ⇒
     *    取与已选两轴**最不平行**的坐标轴，再正交化。 */
    const double lambdaScale = std::fmax(lambda[0], 0.0);
    if ((lambdaScale <= 0.0) || (lambda[2] <= (1.0e-12 * lambdaScale))) {
        double bestK = 0.0;
        double bestScore = -1.0;
        for (int k = 0; k < 3; ++k) {
            const double d0 = std::fabs(axis[0][k]);
            const double d1 = std::fabs(axis[1][k]);
            const double score = std::fmin(d0, d1);
            if (score > bestScore) {
                bestScore = score;
                bestK = static_cast<double>(k);
            }
        }
        double cand[3] = {0.0, 0.0, 0.0};
        cand[static_cast<int>(bestK)] = 1.0;
        /* Gram–Schmidt：先正交于 axis[0]、axis[1] */
        const double dp0 = (cand[0] * axis[0][0]) + (cand[1] * axis[0][1]) + (cand[2] * axis[0][2]);
        const double dp1 = (cand[0] * axis[1][0]) + (cand[1] * axis[1][1]) + (cand[2] * axis[1][2]);
        for (int k = 0; k < 3; ++k) {
            cand[k] -= (dp0 * axis[0][k]) + (dp1 * axis[1][k]);
        }
        const double cl = std::sqrt((cand[0] * cand[0]) + (cand[1] * cand[1]) + (cand[2] * cand[2]));
        if (cl > 0.0) {
            for (int k = 0; k < 3; ++k) {
                axis[2][k] = cand[k] / cl;
            }
        }
    }

    /* ⑤ 右手系：det = +1（若为负则翻转第三轴） */
    const double det = (axis[0][0] * ((axis[1][1] * axis[2][2]) - (axis[1][2] * axis[2][1]))) -
                       (axis[0][1] * ((axis[1][0] * axis[2][2]) - (axis[1][2] * axis[2][0]))) +
                       (axis[0][2] * ((axis[1][0] * axis[2][1]) - (axis[1][1] * axis[2][0])));
    if (det < 0.0) {
        for (int k = 0; k < 3; ++k) {
            axis[2][k] = -axis[2][k];
        }
    }

    /* ⑥ 投影范围 ⇒ 中心与半长 */
    double lo[3] = {0.0, 0.0, 0.0};
    double hi[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < pointCount; ++i) {
        const double d[3] = {points[i].x - mean[0], points[i].y - mean[1], points[i].z - mean[2]};
        for (int k = 0; k < 3; ++k) {
            const double t = (d[0] * axis[k][0]) + (d[1] * axis[k][1]) + (d[2] * axis[k][2]);
            if (i == 0) {
                lo[k] = t;
                hi[k] = t;
            } else {
                if (t < lo[k]) {
                    lo[k] = t;
                }
                if (t > hi[k]) {
                    hi[k] = t;
                }
            }
        }
    }
    double center[3] = {0.0, 0.0, 0.0};
    for (int k = 0; k < 3; ++k) {
        center[k] = mean[k] + (0.5 * (lo[k] + hi[k]));
    }
    for (int k = 0; k < 3; ++k) {
        out->center[k] = center[k];
        out->halfExtents[k] = 0.5 * (hi[k] - lo[k]);
    }
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            out->axes[(r * 3) + c] = axis[r][c];
        }
    }
    /* 误差界：覆盖 E1 舍入（投影与求平均）；特征值间隙带来的方向不确定性**未**
     * 计入（PCA 方向的条件数无上界）⇒ 如实说明，见交付报告。 */
    double scale = 0.0;
    for (int k = 0; k < 3; ++k) {
        scale = std::fmax(scale, std::fabs(hi[k] - lo[k]));
    }
    err->abs = (16.0 * kUnit * (scale + 1.0));
    err->rel = 0.0;
    return XM_OK;
}

}  // extern "C"
