/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GeometryRef.cpp
 *  模块:   tests/Unit/Geometry/Reference（L10 谓词的 O1 逐点对账）
 *  职责:   MPFR 参照的实现（四个谓词的精确符号 + 双精度近似值 + 误差界覆盖判定）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **参照走"字面齐次行列式"这条路**，与被测的"平移 + 提升"代数式在**结构
 *      上**不同 ⇒ 两者一致才说明被测对（21 篇 §4.1）。这不是形式主义：被测的
 *      insphere 曾用过一个"点积 × 叉积分量"的混合式，它与 5×5 定义**不相等**
 *      （五点共球时它取不到零），而当时的参照恰好复刻了同一个式子 ⇒ 对账全绿
 *      却漏掉了错式。**参照复刻被测 ⇒ 参照无价值**：这是本文件存在的教训。
 *
 *      **mpfr_t 变量一律是局部对象**（无文件作用域可变状态：01 篇 §6 / lint
 *      L012 为必须级）⇒ 用一个极小的 RAII 包装类持有。
 *
 *      **近似值的表达式结构与被测实现逐项对应**（同构、独立书写）：例如
 *      orient2d 的近似值是 `(ax−cx)·(by−cy) − (ay−cy)·(bx−cx)`，insphere 的是
 *      同样的"平移 + 提升"式。这样"被测报告的误差界是否覆盖真实误差"这条断言
 *      才有意义（14 篇 §6 锚点 2）。
 *------------------------------------------------------------------------------
 *  依赖:   tests/Unit/Geometry/Reference/GeometryRef.h、MPFR
 *  导出:   xmref 命名空间内的参照函数
 *  不变量: ① 参照不使用被测实现的任何内部量；② mpfr 变量全部是局部对象
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 谓词精确参照）
 *      2026-10-21  rev2  改用**字面齐次行列式**（与被测结构独立）+ 新增外接球
 *                      "幂"语义参照
 *============================================================================*/
#include "GeometryRef.h"

#include <mpfr.h>

namespace {

/// MPFR 数值的极小 RAII 包装（局部对象 ⇒ 无文件作用域可变状态）
class Num {
public:
    Num()
    {
        mpfr_init2(value_, xmref::kRefPrecBits);
    }
    ~Num()
    {
        mpfr_clear(value_);
    }
    Num(const Num&) = delete;
    Num& operator=(const Num&) = delete;

    /// 置为双精度值（精确：double 是二进制浮点，可被高精度精确表示）
    void Set(double x)
    {
        mpfr_set_d(value_, x, MPFR_RNDN);
    }
    /// 置为另一个 Num 的值（精确复制）
    void SetNum(const Num& other)
    {
        mpfr_set(value_, other.raw(), MPFR_RNDN);
    }
    /// 置为两个双精度值之差
    void SetDiff(double a, double b)
    {
        mpfr_set_d(value_, a, MPFR_RNDN);
        Num other;
        other.Set(b);
        mpfr_sub(value_, raw(), other.raw(), MPFR_RNDN);
    }
    /// 置为 a * b
    void SetProd(const Num& a, const Num& b)
    {
        mpfr_mul(value_, a.raw(), b.raw(), MPFR_RNDN);
    }
    /// 置为 a + b
    void SetSum(const Num& a, const Num& b)
    {
        mpfr_add(value_, a.raw(), b.raw(), MPFR_RNDN);
    }
    /// 置为 a − b
    void SetDiff(const Num& a, const Num& b)
    {
        mpfr_sub(value_, a.raw(), b.raw(), MPFR_RNDN);
    }
    /// 置为 a − b（b 是双精度）
    void SetDiffDouble(const Num& a, double b)
    {
        Num other;
        other.Set(b);
        mpfr_sub(value_, a.raw(), other.raw(), MPFR_RNDN);
    }
    /// 置为 a − b（a 是双精度，b 是高精度）
    void SetDiffFromDouble(double a, const Num& b)
    {
        Num other;
        other.Set(a);
        mpfr_sub(value_, other.raw(), b.raw(), MPFR_RNDN);
    }
    /// 置为 a / b
    void SetQuot(const Num& a, const Num& b)
    {
        mpfr_div(value_, a.raw(), b.raw(), MPFR_RNDN);
    }
    /// 取绝对值
    void Abs()
    {
        mpfr_abs(value_, value_, MPFR_RNDN);
    }
    /// 取负
    void Negate()
    {
        mpfr_neg(value_, value_, MPFR_RNDN);
    }
    /// 符号：-1 / 0 / +1
    int Sign() const
    {
        return mpfr_sgn(value_);
    }
    /// |本值| <= bound 是否成立（bound 是双精度）
    bool AbsLeqDouble(double bound) const
    {
        Num other;
        other.Set(bound);
        return mpfr_cmpabs(value_, other.raw()) <= 0;
    }

private:
    mpfr_ptr raw() const
    {
        return const_cast<mpfr_ptr>(value_);
    }
    mpfr_t value_;
};

/// 5×5 的 MPFR 矩阵（行优先；Num 不可拷贝 ⇒ 用定长数组承载）
struct Mat5 {
    Num c[5][5];  ///< 元素；只用前 n×n 部分
};

/// 子矩阵的行列式（按**最后一列**拉普拉斯展开，递归到 0 阶）
/// @param[in] m     5×5 的元素矩阵（行优先）
/// @param[in] rows  参与的行下标
/// @param[in] cols  参与的列下标
/// @param[out] out  行列式
/// @note 展开列固定取最后一列 ⇒ 递归深度 ≤ 5，符号因子 (−1)^(i+1+ncols)。
void DetSub(const Mat5& m, const int* rows, int nrows, const int* cols, int ncols, Num* out)
{
    out->Set(0.0);
    if (ncols == 0) {
        out->Set(1.0);
        return;
    }
    const int lastCol = cols[ncols - 1];
    for (int i = 0; i < nrows; ++i) {
        int subRows[5];
        int subCols[5];
        int nr = 0;
        int nc = 0;
        for (int k = 0; k < nrows; ++k) {
            if (k != i) {
                subRows[nr] = rows[k];
                ++nr;
            }
        }
        for (int k = 0; k < (ncols - 1); ++k) {
            subCols[nc] = cols[k];
            ++nc;
        }
        Num minor;
        Num term;
        DetSub(m, subRows, nr, subCols, nc, &minor);
        term.SetProd(m.c[rows[i]][lastCol], minor);
        if (((i + 1 + ncols) & 1) != 0) {
            term.Negate();
        }
        out->SetSum(*out, term);
    }
}

/// 3×3 行列式（取矩阵左上角 3×3）
void Det3Of(const Mat5& m, Num* out)
{
    const int rows[3] = {0, 1, 2};
    const int cols[3] = {0, 1, 2};
    DetSub(m, rows, 3, cols, 3, out);
}

/// 点到原点的平方距离（精确）
void Norm2Of(const XmPoint3& p, Num* out)
{
    Num x;
    Num y;
    Num z;
    x.Set(p.x);
    y.Set(p.y);
    z.Set(p.z);
    Num xx;
    Num yy;
    Num zz;
    xx.SetProd(x, x);
    yy.SetProd(y, y);
    zz.SetProd(z, z);
    out->SetSum(xx, yy);
    out->SetSum(*out, zz);
}

/// orient2d 的字面 3×3 齐次行列式 `det[x y 1]`
void BuildOrient2d(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c, Mat5* m)
{
    const double xs[3] = {a->x, b->x, c->x};
    const double ys[3] = {a->y, b->y, c->y};
    for (int i = 0; i < 3; ++i) {
        m->c[i][0].Set(xs[i]);
        m->c[i][1].Set(ys[i]);
        m->c[i][2].Set(1.0);
    }
}

/// orient3d 的字面 4×4 齐次行列式 `det[x y z 1]`
void BuildOrient3d(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d,
                   Mat5* m)
{
    const double xs[4] = {a->x, b->x, c->x, d->x};
    const double ys[4] = {a->y, b->y, c->y, d->y};
    const double zs[4] = {a->z, b->z, c->z, d->z};
    for (int i = 0; i < 4; ++i) {
        m->c[i][0].Set(xs[i]);
        m->c[i][1].Set(ys[i]);
        m->c[i][2].Set(zs[i]);
        m->c[i][3].Set(1.0);
    }
}

/// incircle 的字面 4×4 齐次行列式 `det[x y (x²+y²) 1]`
void BuildInCircle(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c, const XmPoint2* d,
                   Mat5* m)
{
    const double xs[4] = {a->x, b->x, c->x, d->x};
    const double ys[4] = {a->y, b->y, c->y, d->y};
    for (int i = 0; i < 4; ++i) {
        Num vx;
        Num vy;
        Num xx;
        Num yy;
        Num rr;
        vx.Set(xs[i]);
        vy.Set(ys[i]);
        xx.SetProd(vx, vx);
        yy.SetProd(vy, vy);
        rr.SetSum(xx, yy);
        m->c[i][0].Set(xs[i]);
        m->c[i][1].Set(ys[i]);
        m->c[i][2].SetNum(rr);
        m->c[i][3].Set(1.0);
    }
}

/// insphere 的字面 5×5 齐次行列式 `det[x y z (x²+y²+z²) 1]`
void BuildInSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d,
                   const XmPoint3* e, Mat5* m)
{
    const double xs[5] = {a->x, b->x, c->x, d->x, e->x};
    const double ys[5] = {a->y, b->y, c->y, d->y, e->y};
    const double zs[5] = {a->z, b->z, c->z, d->z, e->z};
    for (int i = 0; i < 5; ++i) {
        Num vx;
        Num vy;
        Num vz;
        Num xx;
        Num yy;
        Num zz;
        Num rr;
        vx.Set(xs[i]);
        vy.Set(ys[i]);
        vz.Set(zs[i]);
        xx.SetProd(vx, vx);
        yy.SetProd(vy, vy);
        zz.SetProd(vz, vz);
        rr.SetSum(xx, yy);
        rr.SetSum(rr, zz);
        m->c[i][0].Set(xs[i]);
        m->c[i][1].Set(ys[i]);
        m->c[i][2].Set(zs[i]);
        m->c[i][3].SetNum(rr);
        m->c[i][4].Set(1.0);
    }
}

/// 双精度 det3（向量式，与被测实现的表达式同构）
double Det3Vec(const double u[3], const double v[3], const double w[3])
{
    const double t1 = (v[1] * w[2]) - (v[2] * w[1]);
    const double t2 = (v[0] * w[2]) - (v[2] * w[0]);
    const double t3 = (v[0] * w[1]) - (v[1] * w[0]);
    return ((u[0] * t1) - (u[1] * t2)) + (u[2] * t3);
}

}  // namespace

namespace xmref {

int SignOrient2d(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c)
{
    Mat5 m;
    BuildOrient2d(a, b, c, &m);
    const int rows[3] = {0, 1, 2};
    const int cols[3] = {0, 1, 2};
    Num det;
    DetSub(m, rows, 3, cols, 3, &det);
    return det.Sign();
}

int SignOrient3d(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d)
{
    Mat5 m;
    BuildOrient3d(a, b, c, d, &m);
    const int rows[4] = {0, 1, 2, 3};
    const int cols[4] = {0, 1, 2, 3};
    Num det;
    DetSub(m, rows, 4, cols, 4, &det);
    return det.Sign();
}

int SignInCircle(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c, const XmPoint2* d)
{
    Mat5 m;
    BuildInCircle(a, b, c, d, &m);
    const int rows[4] = {0, 1, 2, 3};
    const int cols[4] = {0, 1, 2, 3};
    Num det;
    DetSub(m, rows, 4, cols, 4, &det);
    return det.Sign();
}

int SignInSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d,
                 const XmPoint3* e)
{
    Mat5 m;
    BuildInSphere(a, b, c, d, e, &m);
    const int rows[5] = {0, 1, 2, 3, 4};
    const int cols[5] = {0, 1, 2, 3, 4};
    Num det;
    DetSub(m, rows, 5, cols, 5, &det);
    return det.Sign();
}

double ApproxOrient2d(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c)
{
    const double t1 = a->x - c->x;
    const double t2 = b->y - c->y;
    const double t3 = a->y - c->y;
    const double t4 = b->x - c->x;
    return (t1 * t2) - (t3 * t4);
}

double ApproxOrient3d(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d)
{
    const double adx = a->x - d->x;
    const double ady = a->y - d->y;
    const double adz = a->z - d->z;
    const double bdx = b->x - d->x;
    const double bdy = b->y - d->y;
    const double bdz = b->z - d->z;
    const double cdx = c->x - d->x;
    const double cdy = c->y - d->y;
    const double cdz = c->z - d->z;
    const double m1 = (bdx * cdy) - (cdx * bdy);
    const double m2 = (cdx * ady) - (adx * cdy);
    const double m3 = (adx * bdy) - (bdx * ady);
    const double w1 = adz * m1;
    const double w2 = bdz * m2;
    const double w3 = cdz * m3;
    return (w1 + w2) + w3;
}

double ApproxInCircle(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c, const XmPoint2* d)
{
    const double adx = a->x - d->x;
    const double ady = a->y - d->y;
    const double bdx = b->x - d->x;
    const double bdy = b->y - d->y;
    const double cdx = c->x - d->x;
    const double cdy = c->y - d->y;
    const double alift = (adx * adx) + (ady * ady);
    const double blift = (bdx * bdx) + (bdy * bdy);
    const double clift = (cdx * cdx) + (cdy * cdy);
    const double m1 = (bdx * cdy) - (cdx * bdy);
    const double m2 = (cdx * ady) - (adx * cdy);
    const double m3 = (adx * bdy) - (bdx * ady);
    const double w1 = alift * m1;
    const double w2 = blift * m2;
    const double w3 = clift * m3;
    return (w1 + w2) + w3;
}

double ApproxInSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d,
                      const XmPoint3* e)
{
    /* 平移到 d 之后的四个向量（与被测实现的快速路径同构） */
    const double av[3] = {a->x - d->x, a->y - d->y, a->z - d->z};
    const double bv[3] = {b->x - d->x, b->y - d->y, b->z - d->z};
    const double cv[3] = {c->x - d->x, c->y - d->y, c->z - d->z};
    const double ev[3] = {e->x - d->x, e->y - d->y, e->z - d->z};

    const double na = ((av[0] * av[0]) + (av[1] * av[1])) + (av[2] * av[2]);
    const double nb = ((bv[0] * bv[0]) + (bv[1] * bv[1])) + (bv[2] * bv[2]);
    const double nc = ((cv[0] * cv[0]) + (cv[1] * cv[1])) + (cv[2] * cv[2]);
    const double ne = ((ev[0] * ev[0]) + (ev[1] * ev[1])) + (ev[2] * ev[2]);

    const double d1 = Det3Vec(bv, cv, ev);
    const double d2 = Det3Vec(av, cv, ev);
    const double d3 = Det3Vec(av, bv, ev);
    const double d4 = Det3Vec(av, bv, cv);

    const double t1 = na * d1;
    const double t2 = nb * d2;
    const double t3 = nc * d3;
    const double t4 = ne * d4;
    return ((t1 - t2) + (t3 - t4));
}

bool BoundCoversOrient2d(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c, double approx,
                         double bound)
{
    Mat5 m;
    BuildOrient2d(a, b, c, &m);
    const int rows[3] = {0, 1, 2};
    const int cols[3] = {0, 1, 2};
    Num det;
    DetSub(m, rows, 3, cols, 3, &det);
    det.SetDiffDouble(det, approx);
    det.Abs();
    return det.AbsLeqDouble(bound);
}

bool BoundCoversOrient3d(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c,
                         const XmPoint3* d, double approx, double bound)
{
    Mat5 m;
    BuildOrient3d(a, b, c, d, &m);
    const int rows[4] = {0, 1, 2, 3};
    const int cols[4] = {0, 1, 2, 3};
    Num det;
    DetSub(m, rows, 4, cols, 4, &det);
    det.SetDiffDouble(det, approx);
    det.Abs();
    return det.AbsLeqDouble(bound);
}

bool BoundCoversInCircle(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c,
                         const XmPoint2* d, double approx, double bound)
{
    Mat5 m;
    BuildInCircle(a, b, c, d, &m);
    const int rows[4] = {0, 1, 2, 3};
    const int cols[4] = {0, 1, 2, 3};
    Num det;
    DetSub(m, rows, 4, cols, 4, &det);
    det.SetDiffDouble(det, approx);
    det.Abs();
    return det.AbsLeqDouble(bound);
}

bool BoundCoversInSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c,
                         const XmPoint3* d, const XmPoint3* e, double approx, double bound)
{
    Mat5 m;
    BuildInSphere(a, b, c, d, e, &m);
    const int rows[5] = {0, 1, 2, 3, 4};
    const int cols[5] = {0, 1, 2, 3, 4};
    Num det;
    DetSub(m, rows, 5, cols, 5, &det);
    det.SetDiffDouble(det, approx);
    det.Abs();
    return det.AbsLeqDouble(bound);
}

int PowerSignInSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d,
                      const XmPoint3* e)
{
    /* 外接球心 o 满足 2(a−d)·o = |a|² − |d|²（其余两行同理）⇒ 3×3 方程组 */
    Mat5 sys;
    const double av[3] = {2.0 * (a->x - d->x), 2.0 * (a->y - d->y), 2.0 * (a->z - d->z)};
    const double bv[3] = {2.0 * (b->x - d->x), 2.0 * (b->y - d->y), 2.0 * (b->z - d->z)};
    const double cv[3] = {2.0 * (c->x - d->x), 2.0 * (c->y - d->y), 2.0 * (c->z - d->z)};
    for (int k = 0; k < 3; ++k) {
        sys.c[0][k].Set(av[k]);
        sys.c[1][k].Set(bv[k]);
        sys.c[2][k].Set(cv[k]);
    }

    Num da;
    Num db;
    Num dc;
    Num dd;
    Norm2Of(*a, &da);
    Norm2Of(*b, &db);
    Norm2Of(*c, &dc);
    Norm2Of(*d, &dd);
    Num ra;
    Num rb;
    Num rc;
    ra.SetDiff(da, dd);
    rb.SetDiff(db, dd);
    rc.SetDiff(dc, dd);

    Num detM;
    Det3Of(sys, &detM);
    if (detM.Sign() == 0) {
        /* a、b、c、d 共面 ⇒ 外接球不存在 ⇒ 本参照不可用 */
        return 3;
    }

    /* 克拉默法则：分别用 rhs 替换第 0/1/2 列 */
    Mat5 sx;
    Mat5 sy;
    Mat5 sz;
    for (int r = 0; r < 3; ++r) {
        for (int k = 0; k < 3; ++k) {
            sx.c[r][k].SetNum(sys.c[r][k]);
            sy.c[r][k].SetNum(sys.c[r][k]);
            sz.c[r][k].SetNum(sys.c[r][k]);
        }
    }
    sx.c[0][0].SetNum(ra);
    sx.c[1][0].SetNum(rb);
    sx.c[2][0].SetNum(rc);
    sy.c[0][1].SetNum(ra);
    sy.c[1][1].SetNum(rb);
    sy.c[2][1].SetNum(rc);
    sz.c[0][2].SetNum(ra);
    sz.c[1][2].SetNum(rb);
    sz.c[2][2].SetNum(rc);

    Num detX;
    Num detY;
    Num detZ;
    Det3Of(sx, &detX);
    Det3Of(sy, &detY);
    Det3Of(sz, &detZ);
    Num ox;
    Num oy;
    Num oz;
    ox.SetQuot(detX, detM);
    oy.SetQuot(detY, detM);
    oz.SetQuot(detZ, detM);

    /* power = |e−o|² − |a−o|²（负 = 球内，正 = 球外） */
    Num ex;
    Num ey;
    Num ez;
    ex.SetDiffFromDouble(e->x, ox);
    ey.SetDiffFromDouble(e->y, oy);
    ez.SetDiffFromDouble(e->z, oz);
    Num eo;
    eo.SetProd(ex, ex);
    {
        Num t;
        t.SetProd(ey, ey);
        eo.SetSum(eo, t);
        t.SetProd(ez, ez);
        eo.SetSum(eo, t);
    }
    Num ax;
    Num ay;
    Num az;
    ax.SetDiffFromDouble(a->x, ox);
    ay.SetDiffFromDouble(a->y, oy);
    az.SetDiffFromDouble(a->z, oz);
    Num ao;
    ao.SetProd(ax, ax);
    {
        Num t;
        t.SetProd(ay, ay);
        ao.SetSum(ao, t);
        t.SetProd(az, az);
        ao.SetSum(ao, t);
    }
    Num power;
    power.SetDiff(eo, ao);
    return power.Sign();
}

}  // namespace xmref
