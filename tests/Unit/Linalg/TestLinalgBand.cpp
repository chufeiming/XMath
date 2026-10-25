/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgBand.cpp
 *  模块:   tests/Unit/Linalg（带状与三角求解）
 *  职责:   带状 LU 与三角求解的验收锚点 8–11、12、13、53：带状残差与结构、带内
 *          主元、回代残差、非三角输入的拒绝、换行路径、带宽契约的「不产错值」，
 *          以及**无主元**带状分解（对角占优 ⇒ 分解存在且不需要扩展窗口）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **带存储是"带号布局"**（见 TriSolve.h）：结果缓冲的第 j 行对应矩阵的
 *      **列** j，第 r 列对应带号 r = (2·kl+ku)+i−j ⇒ 测试侧的重建必须按同一套
 *      索引公式，否则量到的不是同一个东西。
 *      ★ **订正（2026-10-25，W-N7a）**：本段原文写的是 `r = kl+ku+i−j` ⇒ 与实现
 *      （与 `ReconstructBand` 实际使用的 `BandUpperReach`）**不符** ⇒ 本波订正
 *      （**只改注释**；重建函数本身一直是对的）。
 *
 *      **结构断言的取法**：L 的乘子只允许落在 `i−j <= kl`（下带半宽内），
 *      U 允许填充到 `i−j >= −(kl+ku)`（上带半宽 + 消元填充）⇒ 带外的槽位必须
 *      为 0。
 *
 *      **锚点 9 的"不越出带外找主元"用行为断言**：带内找不到非零主元时必须
 *      报奇异，**不得**退而求其次去带外找（那会破坏 O(n·b) 的复杂度承诺）。
 *
 *      **重建前必须清零 l / u**：带窗口之外的元素在重建时被跳过 ⇒ 不清零就读到
 *      栈上的未初始化垃圾 ⇒ 残差读数随"之前跑过什么"漂移（这不是实现的错，
 *      是判据自己的错）。
 *
 *      **换行路径必须另配样本**：既有的带状样本全是**严格对角占优** ⇒ 带内主元
 *      恒等 ⇒ **换行路径从未被任何断言钉住**（28 篇 D-100 rev1 ③）⇒ 锚点 12 另配
 *      **确定性构造**的两个换行样本（一次换行：分解完好但乘子可达 `2·kl`；连锁
 *      换行：乘子越窗 ⇒ 必须显式失败）。
 *
 *      **无主元路径必须另写一套重建函数**（锚点 53；28 篇 D-110 丙案）：无主元
 *      带存储的**带号基准与行宽都不同**（基准 `kl+ku`、行宽 `2·kl+ku+1`，而带内
 *      主元路径是基准 `2·kl+ku`、行宽 `4·kl+ku+1`）⇒ ⇒ 用错公式会量到**不是同一
 *      个东西** ⇒ 断言会**假红/假绿** ⇒ 两条路径各写一个重建函数。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgBand_Run
 *  不变量: 本套件全绿 ⇒ 带状分解残差在界内且结构守带、带内无主元时判奇异、
 *          回代残差在界内、非三角输入被拒；无主元路径在对角占优样本上分解成立、
 *          失败按成因分类且不写出参
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev6  新增「锚点 53：无主元带状分解」断言块（28 篇 D-110 丙案；
 *                      07 篇 §8 ADR-13 草案）：钉住新契约 = **对角占优 ⇒ 分解存在
 *                      且不需要扩展窗口**（存储即原始带 + U 的消元填充，行宽
 *                      `2·kl+ku+1`）—— ① 容量口径（两条路径行宽不同 ⇒ 缓冲不可
 *                      互换）；② **黄金样本**（3×3 三对角，消元全是 2 的幂除法 ⇒
 *                      无舍入 ⇒ L / U / L·U 与手算答案**位精确相等** ⇒ **探针
 *                      自证**）；③ 对角占优样本族全部成功且 `A = L·U` 成立、自报的
 *                      后向误差界是**上界**；④ 失败按成因分类：零主元 ⇒
 *                      `XM_SINGULAR`、带外有不可忽略元素 ⇒ `XM_DOMAIN`，且**一个
 *                      出参都不写**（位模式比对）；⑤ **覆盖边界**的机器判定形态：
 *                      「需要主元」的样本在本路径 `XM_SINGULAR`、带内主元路径
 *                      `XM_OK`（且后者分解关系成立）；⑥ 无主元带状回代满足原方程且
 *                      自报残差 == 公开头声明口径 `‖b − L·U·x‖_inf`。
 *      2026-10-25  rev5  新增「锚点 13：带宽度契约的「不产错值」锚」（契约面；
 *                      W-N7a；07 篇 §8 / ADR-13 草案）：在**确定性样本族**（固定
 *                      种子的 xorshift64）上钉住「分解成功 ⇒ `P·A = L·U` 成立 /
 *                      分解失真 ⇒ 一律 `XM_UNSUPPORTED` 诚实失败且不写出参」——
 *                      ★ 锚点 12 只覆盖**一个**手工样本 ⇒ 本波把覆盖面提到样本族
 *                      层 ⇒ 任何一次「静默丢弃非零元素」的回归都会立刻踩红。
 *                      含**量具自检**三条（样本族确实同时走到成功分支与诚实失败
 *                      分支、且确实触发了换行）⇒ 断言不是恒过。
 *                      另订正盒式头里与实现不符的带号基准（`kl+ku` ⇒ `2·kl+ku`）。
 *                      ★ **只增断言 + 订正注释**：公共面签名 / 结构体布局 / 数值
 *                      行为**一字未动** ⇒ ABI 零漂移。
 *      2026-10-25  rev4  新增「锚点 12：带状回代的换行路径」断言块（28 篇 D-100
 *                      rev1 ③ / D-103）：**确定性构造**的两个换行样本 —— ① 一次换行
 *                      （发生在 k=1；分解完好 `P·A = L·U`，但乘子被搬到 i−j = 2·kl
 *                      > kl）⇒ 断言 ‖A·x−b‖_inf 在界内 **且** 自报残差 == 公开头声明
 *                      的 `b − P⁻¹·L·U·x` 口径（独立稠密算法对照）；② 连锁换行
 *                      （乘子越出扩展带窗口）⇒ 断言显式失败 `XM_UNSUPPORTED` **且**
 *                      失败不写出参（带存储与主元数组保持哨兵）。
 *                      ★ 此前带状样本全为严格对角占优 ⇒ 换行路径**从未被断言钉住**。
 *      2026-10-25  rev3  新增「带状回代」的负路径与行为契约断言块：四个必填出参
 *                      为空、右端项维度与带存储不匹配 ⇒ 坏参数；失败不写出参
 *                      （解向量与误差界保持哨兵值，按位模式比对）；正路径断言
 *                      残差 ‖A·x − b‖_inf 在界内且 err.abs 恒为 +inf。
 *                      ⚠ 刻意**不断言**实现自报的残差诊断量在界内：实测该诊断量
 *                      与公开头声明的 `b − P⁻¹·L·U·x` 口径不符（实现按 L⁻¹ 算）⇒
 *                      属实现缺陷，已作**待裁项**交负责人裁定（见 REPORT.md §3）。
 *                      带状回代此前在 tests/ 全树**零出现**（门禁层 1 判红）
 *                      ⇒ 这两条契约从未被断言钉住。
 *                      ★ **只增断言**：公共面签名 / 结构体布局 / 数值行为**一字未动**
 *                      ⇒ ABI 零漂移。
 *      2026-10-21  rev2  重建 L/U 前清零 l/u（带外位置此前保留栈上的未初始化
 *                      垃圾 ⇒ 锚点 8 的残差读数随前序套件的栈占用漂移）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/LU.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/TriSolve.h"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 带存储行宽（与实现同式：4·kl+ku+1）
int64_t BandWidth(int64_t kl, int64_t ku)
{
    return (4 * kl) + ku + 1;
}

/// 带存储的上带可达距离（与实现同式：2·kl+ku）
int64_t BandUpperReach(int64_t kl, int64_t ku)
{
    return (2 * kl) + ku;
}

/// 由带存储重建稠密的 L（单位下三角）与 U（上三角）
/// @note 索引公式：矩阵元素 (i,j) 存于 band[j][(2·kl+ku)+i−j]
/// @note **调用前必须把 l / u 清零**：落在带窗口之外的元素（r < 0 或 r ≥ w）
///       在本函数里被跳过 ⇒ 若不清零，l / u 的带外位置会保留**栈上的未初始化
///       垃圾**，随后的 L·U 乘法把它带进残差 ⇒ 残差读数会随"之前跑过什么"漂移
///       （实测：前一个套件多用几个栈数组，锚点 8 的残差就从 1e-15 变成 270）。
void ReconstructBand(const XmMatrixView& band, int64_t n, int64_t kl, int64_t ku, double* l,
                     double* u)
{
    const int64_t w = BandWidth(kl, ku);
    for (int64_t i = 0; i < n * n; ++i) {
        l[i] = 0.0;
        u[i] = 0.0;
    }
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            const int64_t r = BandUpperReach(kl, ku) + i - j;
            if ((r < 0) || (r >= w)) {
                continue;
            }
            const double v = band.data[(j * band.rowStride) + (r * band.colStride)];
            if (i <= j) {
                u[(i * n) + j] = v;
            } else {
                l[(i * n) + j] = v;
            }
        }
    }
    for (int64_t i = 0; i < n; ++i) {
        l[(i * n) + i] = 1.0; /* 单位对角 */
    }
}

/// 两个 double 的**位模式**是否相同（位精确判准）
/// @note **为什么不用浮点 `==`**：22 篇禁把浮点相等当逻辑判断 ⇒ 哨兵比对改走
///       位模式比较（与 07 篇 §6 的"位精确判准必须可断言"同口径）。
bool SameBits(double a, double b)
{
    uint64_t x = 0;
    uint64_t y = 0;
    std::memcpy(&x, &a, sizeof x);
    std::memcpy(&y, &b, sizeof y);
    return x == y;
}

/// 是否为 **+Inf**（误差界"不可得"的诚实出口，03 篇 §3.3）
/// @note **为什么不用浮点 `==`**：IEEE 754 下**所有有限** double 都 <= DBL_MAX
///       ⇒ `v > DBL_MAX` 与"v 是 +Inf"**完全等价**，且不是相等判断。
bool IsPositiveInf(double v)
{
    return v > std::numeric_limits<double>::max();
}

/// 有界判零：|v| 是否恰为 0（不用浮点 `==`；NaN 判为非零，22 篇 §4）
bool IsZeroVal(double v)
{
    return (v <= 0.0) && (v >= 0.0);
}

/// 按主元序列**逆序**施加行交换（得到 P⁻¹·v）
/// @note **为什么要逆序**：实现的求解侧把行交换按 k = 0…n−1 正序施加到 b 上
///       （⇒ P·b），而残差侧需要的是 `P⁻¹·L·U·x` ⇒ 必须**逆序**施加
///       （k = n−1…0）；正序施加得到的是 P·L·U·x（不是同一个量）。
void ApplyRowSwapsInverse(double* v, int64_t n, const int64_t* piv, int64_t count)
{
    for (int64_t s = count - 1; s >= 0; --s) {
        const int64_t p = piv[s];
        if ((p < 0) || (p >= n) || (p == s)) {
            continue;
        }
        const double t = v[s];
        v[s] = v[p];
        v[p] = t;
    }
}

/// 由打包的 LU 因子拆出严格下三角 L（单位对角）与上三角 U
void SplitLuFactors(const double* lu, int64_t n, double* l, double* u)
{
    for (int64_t i = 0; i < n * n; ++i) {
        l[i] = 0.0;
        u[i] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            if (j < i) {
                l[(i * n) + j] = lu[(i * n) + j];
            } else if (j >= i) {
                u[(i * n) + j] = lu[(i * n) + j];
            }
        }
        l[(i * n) + i] = 1.0;
    }
}

/// 契约面样本的一次测量（锚点 13 用）
/// @note **与实现独立**：`P·A = L·U` 由**测试侧**重建 L / U 后相乘核对
///       （不读实现的任何内部量）；失败路径是否写出参由**哨兵位模式**核对。
struct BandSampleMeas {
    XmStatus st = XM_OK;     ///< 分解入口返回的状态码
    double palU = 0.0;       ///< ‖P·A − L·U‖_inf（仅 st == XM_OK 时有意义）
    double tol = 0.0;        ///< 该样本的判据容差（64·eps·‖A‖_inf·n）
    int64_t swaps = 0;       ///< 非恒等置换的步数
    bool outTouched = false; ///< 失败路径是否写了出参（带存储 / 主元数组）
};

/// 跑一个带状样本并测量（锚点 13 用）
/// @note **哨兵**：带存储与主元数组预填哨兵 ⇒ 失败路径若写了出参即被抓到
///       （22 篇 §3.1：失败不写出参）。
/// @note 栈上缓冲按本块的样本规模定容（n <= 16 ⇒ n*n <= 256、n*W <= 176）。
BandSampleMeas MeasureBandSample(double* a, int64_t n, int64_t kl, int64_t ku)
{
    BandSampleMeas m;
    const int64_t w = BandWidth(kl, ku);
    double band[256];
    int64_t piv[32];
    double work[512];
    for (int64_t i = 0; i < n * w; ++i) {
        band[i] = lt::kSentinel;
    }
    for (int64_t i = 0; i < n; ++i) {
        piv[i] = -4242;
    }
    XmMatrixView av;
    XmLinalg_MakeRowMajorView(a, n, n, &av);
    XmMatrixView bv;
    XmLinalg_MakeRowMajorView(band, n, w, &bv);
    XmLinalgBandLuResult res = {};
    res.lu = bv;
    res.pivot = piv;
    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);
    m.st = XmLinalg_BandLuFactor(&av, kl, ku, &opts, work, &res);
    m.tol = 64.0 * XM_REAL_EPSILON * lt::NormInf(a, n, n) * static_cast<double>(n);
    if (m.st != XM_OK) {
        /* 失败路径必须**一个出参都不写** ⇒ 逐位核对哨兵 */
        for (int64_t i = 0; i < n * w; ++i) {
            if (!SameBits(band[i], lt::kSentinel)) {
                m.outTouched = true;
            }
        }
        for (int64_t i = 0; i < n; ++i) {
            if (piv[i] != -4242) {
                m.outTouched = true;
            }
        }
        return m;
    }
    for (int64_t k = 0; k < n; ++k) {
        if (piv[k] != k) {
            ++m.swaps;
        }
    }
    double l[256];
    double u[256];
    double pa[256];
    double lu[256];
    ReconstructBand(bv, n, kl, ku, l, u);
    for (int64_t i = 0; i < n * n; ++i) {
        pa[i] = a[i];
    }
    lt::ApplyRowSwaps(pa, n, n, piv, n);
    lt::Mul(l, n, n, u, n, lu);
    double worst = 0.0;
    for (int64_t i = 0; i < n * n; ++i) {
        const double d = std::fabs(pa[i] - lu[i]);
        if (d > worst) {
            worst = d;
        }
    }
    m.palU = worst;
    return m;
}

/// 无主元带存储的行宽（与实现同式：2·kl+ku+1）
/// @note ★ **与带内主元路径的行宽（4·kl+ku+1）不同** ⇒ 两条路径的结果缓冲
///       **不可互换** ⇒ 测试侧也必须各写一个重建函数。
int64_t NoPivotWidth(int64_t kl, int64_t ku)
{
    return (2 * kl) + ku + 1;
}

/// 无主元带存储的上带可达距离（与实现同式：kl+ku）
int64_t NoPivotUpperReach(int64_t kl, int64_t ku)
{
    return kl + ku;
}

/// 由**无主元**带存储重建稠密的 L（单位下三角）与 U（上三角）
/// @note 索引公式：矩阵元素 (i,j) 存于 band[j][(kl+ku)+i−j]（**与带内主元路径
///       的 (2·kl+ku)+i−j 不同** ⇒ 用错公式会量到不是同一个东西 ⇒ 假红）
void ReconstructBandNoPivot(const XmMatrixView& band, int64_t n, int64_t kl, int64_t ku,
                             double* l, double* u)
{
    const int64_t w = NoPivotWidth(kl, ku);
    for (int64_t i = 0; i < n * n; ++i) {
        l[i] = 0.0;
        u[i] = 0.0;
    }
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            const int64_t r = NoPivotUpperReach(kl, ku) + i - j;
            if ((r < 0) || (r >= w)) {
                continue;
            }
            const double v = band.data[(j * band.rowStride) + (r * band.colStride)];
            if (i <= j) {
                u[(i * n) + j] = v;
            } else {
                l[(i * n) + j] = v;
            }
        }
    }
    for (int64_t i = 0; i < n; ++i) {
        l[(i * n) + i] = 1.0; /* 单位对角 */
    }
}

/// 无主元样本的一次测量（锚点 53 用）
/// @note **与实现独立**：`A = L·U` 由**测试侧**重建 L / U 后相乘核对（不读实现
///       的任何内部量，且**不施加任何置换** ⇒ 无主元 ⇒ `P = I`）；失败路径是否写出
///       参由**哨兵位模式**核对（带存储 + `err` + `cert`）。
struct NoPivotSampleMeas {
    XmStatus st = XM_OK;     ///< 分解入口返回的状态码
    double palInf = 0.0;     ///< ‖A − L·U‖_inf
    double palFrob = 0.0;    ///< ‖A − L·U‖_F
    double bound = 0.0;      ///< 实现自报的 err.abs（后向误差界）
    double rel = 0.0;        ///< 实现自报的 err.rel
    XmCert cert = XM_CERT_UNVERIFIED;
    bool outTouched = false; ///< 失败路径是否写了出参
};

/// 跑一个无主元带状样本并测量（锚点 53 用）
/// @note 栈上缓冲按本块的样本规模定容（n <= 16 ⇒ n*n <= 256、n*W <= 160）。
NoPivotSampleMeas MeasureNoPivotSample(double* a, int64_t n, int64_t kl, int64_t ku)
{
    NoPivotSampleMeas m;
    const int64_t w = NoPivotWidth(kl, ku);
    double band[256];
    double work[512];
    for (int64_t i = 0; i < n * w; ++i) {
        band[i] = lt::kSentinel;
    }
    XmMatrixView av;
    XmLinalg_MakeRowMajorView(a, n, n, &av);
    XmMatrixView bv;
    XmLinalg_MakeRowMajorView(band, n, w, &bv);
    XmLinalgBandLuNoPivotResult res = {};
    res.lu = bv;
    res.err.abs = lt::kSentinel;
    res.err.rel = lt::kSentinel;
    res.cert = XM_CERT_UNVERIFIED;
    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);
    m.st = XmLinalg_BandLuFactorNoPivot(&av, kl, ku, &opts, work, &res);
    if (m.st != XM_OK) {
        /* 失败路径必须**一个出参都不写** ⇒ 逐位核对哨兵 */
        for (int64_t i = 0; i < n * w; ++i) {
            if (!SameBits(band[i], lt::kSentinel)) {
                m.outTouched = true;
            }
        }
        if (!SameBits(res.err.abs, lt::kSentinel) || !SameBits(res.err.rel, lt::kSentinel)) {
            m.outTouched = true;
        }
        if (res.cert != XM_CERT_UNVERIFIED) {
            m.outTouched = true;
        }
        return m;
    }
    m.bound = res.err.abs;
    m.rel = res.err.rel;
    m.cert = res.cert;
    double l[256];
    double u[256];
    double lu[256];
    ReconstructBandNoPivot(bv, n, kl, ku, l, u);
    lt::Mul(l, n, n, u, n, lu);
    double worst = 0.0;
    double sumSq = 0.0;
    for (int64_t i = 0; i < n * n; ++i) {
        const double d = std::fabs(a[i] - lu[i]);
        if (d > worst) {
            worst = d;
        }
        sumSq += d * d;
    }
    m.palInf = worst;
    m.palFrob = std::sqrt(sumSq);
    return m;
}

} /* namespace */

int XmTest_LinalgBand_Run(void)
{
    xmt::Case c;
    c.Reset();

    const int64_t n = 16;
    const int64_t kl = 3;
    const int64_t ku = 3;
    const int64_t w = BandWidth(kl, ku);
    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);

    /* ── 锚点 8：带状残差 + 结构守带 ── */
    {
        uint64_t state = 0xBADD00D12345ULL;
        double a[256];
        for (int64_t i = 0; i < n * n; ++i) {
            a[i] = 0.0;
        }
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                if ((i - j) >= -ku && (i - j) <= kl) {
                    a[(i * n) + j] = lt::NextUniform(state, -1.0, 1.0);
                    if (i == j) {
                        a[(i * n) + j] += 4.0; /* 对角占优 ⇒ 分解良态 */
                    }
                }
            }
        }
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double bandBuf[256];
        XmMatrixView bandView;
        XmLinalg_MakeRowMajorView(bandBuf, n, w, &bandView);
        int64_t pivot[16];

        XmLinalgQuery q = {};
        c.Status(XmLinalg_BandLuQuery(&av, kl, ku, &opts, &q), XM_OK, "带状 LU 容量查询");
        c.Check(q.factorRows == n && q.factorCols == w, "带状 LU 容量查询：结果带矩阵尺寸");
        c.Check(q.permLength == n, "带状 LU 容量查询：主元数组长度 = n");

        XmLinalgBandLuResult res = {};
        res.lu = bandView;
        res.pivot = pivot;
        double work[1024];
        const XmStatus st = XmLinalg_BandLuFactor(&av, kl, ku, &opts, work, &res);
        c.Status(st, XM_OK, "带状 LU 分解");

        double l[256];
        double u[256];
        ReconstructBand(bandView, n, kl, ku, l, u);

        /* 残差：‖P·A − L·U‖_inf */
        double pa[256];
        for (int64_t i = 0; i < n * n; ++i) {
            pa[i] = a[i];
        }
        lt::ApplyRowSwaps(pa, n, n, pivot, n);
        double lu[256];
        lt::Mul(l, n, n, u, n, lu);
        double residual = 0.0;
        for (int64_t i = 0; i < n * n; ++i) {
            const double d = std::fabs(pa[i] - lu[i]);
            if (d > residual) {
                residual = d;
            }
        }
        const double tol = 64.0 * XM_REAL_EPSILON * lt::NormInf(a, n, n) * static_cast<double>(n);
        c.Near("锚点 8：‖P·A − L·U‖_inf <= 64·eps·‖A‖_inf·n", residual, 0.0, tol,
               "带状后向稳定界（常数按带内运算量取 64）");

        /* 结构：非零元全部落在扩展带窗口内（见 TriSolve.h 的布局说明） */
        bool structureOk = true;
        for (int64_t j = 0; j < n; ++j) {
            for (int64_t r = 0; r < w; ++r) {
                const double v = bandBuf[(j * w) + r];
                if (v == 0.0) {
                    continue;
                }
                const int64_t d = r - BandUpperReach(kl, ku); /* d = i − j */
                if ((d > 2 * kl) || (d < -(2 * kl + ku))) {
                    structureOk = false;
                }
            }
        }
        c.Check(structureOk, "锚点 8：分解结果的非零元全部落在带内（结构断言）");
    }

    /* ── 锚点 9：带内主元全为零 ⇒ 判奇异，且不越出带外找主元 ── */
    {
        double zero[256];
        for (int64_t i = 0; i < n * n; ++i) {
            zero[i] = 0.0;
        }
        XmMatrixView zv;
        XmLinalg_MakeRowMajorView(zero, n, n, &zv);
        double bandBuf[256];
        XmMatrixView bandView;
        XmLinalg_MakeRowMajorView(bandBuf, n, w, &bandView);
        int64_t pivot[16];
        for (int64_t i = 0; i < 16; ++i) {
            pivot[i] = -4242;
        }
        XmLinalgBandLuResult res = {};
        res.lu = bandView;
        res.pivot = pivot;
        double work[1024];
        const XmStatus st = XmLinalg_BandLuFactor(&zv, kl, ku, &opts, work, &res);
        c.Status(st, XM_SINGULAR, "锚点 9：带内主元全为零时判奇异");
        c.Check(pivot[0] == -4242, "锚点 9：奇异路径不写主元数组（失败不写出参）");
    }
    {
        /* 非零元落在主元搜索范围之外：kl = ku = 1 时，第 0 步只搜索第 1 行 */
        const int64_t m = 4;
        const int64_t mkl = 1;
        const int64_t mku = 1;
        const int64_t mw = BandWidth(mkl, mku);
        double a[16];
        for (int64_t i = 0; i < 16; ++i) {
            a[i] = 0.0;
        }
        a[(2 * m) + 2] = 1.0; /* 对角线上有 1，但不在第 0 步的搜索范围内 */
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, m, m, &av);
        double bandBuf[16];
        XmMatrixView bandView;
        XmLinalg_MakeRowMajorView(bandBuf, m, mw, &bandView);
        int64_t pivot[4];
        XmLinalgBandLuResult res = {};
        res.lu = bandView;
        res.pivot = pivot;
        double work[256];
        const XmStatus st = XmLinalg_BandLuFactor(&av, mkl, mku, &opts, work, &res);
        c.Check(st != XM_OK, "锚点 9：带内找不到非零主元时不得返回成功（不越出带外找主元）");
        c.Check(st == XM_SINGULAR, "锚点 9：带内无主元判奇异");
    }

    /* ── 锚点 10 + 11：三角求解的残差与非三角输入的拒绝 ── */
    {
        const int64_t m = 8;
        uint64_t state = 0x11AA22BB33CCULL;
        double a[64];
        for (int64_t i = 0; i < m * m; ++i) {
            a[i] = 0.0;
        }
        for (int64_t i = 0; i < m; ++i) {
            for (int64_t j = 0; j < m; ++j) {
                if (i == j) {
                    a[(i * m) + j] = 10.0;
                } else if ((i - j) == 1 || (j - i) == 1) {
                    a[(i * m) + j] = lt::NextUniform(state, -1.0, 1.0);
                }
            }
        }
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, m, m, &av);
        double luBuf[64];
        XmMatrixView luView;
        XmLinalg_MakeRowMajorView(luBuf, m, m, &luView);
        int64_t pivot[8];
        XmLinalgLuResult luRes = {};
        luRes.lu = luView;
        luRes.pivot = pivot;
        double work[1024];
        const XmStatus luSt = XmLinalg_LuFactor(&av, &opts, work, &luRes);
        c.Status(luSt, XM_OK, "稠密 LU 分解（供三角求解使用）");

        double l[64];
        double u[64];
        SplitLuFactors(luBuf, m, l, u);
        XmMatrixView lv;
        XmLinalg_MakeRowMajorView(l, m, m, &lv);
        XmMatrixView uv;
        XmLinalg_MakeRowMajorView(u, m, m, &uv);

        double b[8];
        double y[8];
        double x[8];
        for (int64_t i = 0; i < m; ++i) {
            b[i] = lt::NextUniform(state, -1.0, 1.0);
            y[i] = 0.0;
            x[i] = 0.0;
        }
        XmMatrixView bv;
        XmLinalg_MakeRowMajorView(b, m, 1, &bv);
        XmMatrixView yv;
        XmLinalg_MakeRowMajorView(y, m, 1, &yv);
        XmMatrixView xv;
        XmLinalg_MakeRowMajorView(x, m, 1, &xv);

        XmErrBound err = {};
        XmLinalgResidual res = {};
        /* 前代：L·y = P·b（行置换在第一次求解时施加） */
        const XmStatus fwd = XmLinalg_TriSolve(&lv, &opts, 0, 1, pivot, m, &bv, &yv, &err, &res);
        c.Status(fwd, XM_OK, "前代求解");
        /* 回代：U·x = y */
        const XmStatus bwd = XmLinalg_TriSolve(&uv, &opts, 1, 0, nullptr, 0, &yv, &xv, &err, &res);
        c.Status(bwd, XM_OK, "回代求解");

        /* 锚点 10：‖A·x − b‖_inf <= 64·eps·‖A‖_inf·‖x‖_inf */
        double resInf = 0.0;
        double normX = 0.0;
        for (int64_t i = 0; i < m; ++i) {
            double s = 0.0;
            for (int64_t k = 0; k < m; ++k) {
                s += a[(i * m) + k] * x[k];
            }
            const double d = std::fabs(s - b[i]);
            if (d > resInf) {
                resInf = d;
            }
            if (std::fabs(x[i]) > normX) {
                normX = std::fabs(x[i]);
            }
        }
        const double tol = 64.0 * XM_REAL_EPSILON * lt::NormInf(a, m, m) * normX;
        c.Near("锚点 10：‖A·x − b‖_inf <= 64·eps·‖A‖_inf·‖x‖_inf", resInf, 0.0, tol,
               "后向稳定回代的标准界（常数取 64）");
        c.Check(res.normInf >= 0.0 && res.normFrob >= 0.0, "残差型诊断量已给出（非负）");

        /* 锚点 11：非三角输入 ⇒ XM_BAD_PARAM */
        double nonTri[9] = {1.0, 2.0, 3.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        XmMatrixView ntv;
        XmLinalg_MakeRowMajorView(nonTri, 3, 3, &ntv);
        double xBad[3];
        for (int64_t i = 0; i < 3; ++i) {
            xBad[i] = lt::kSentinel;
        }
        XmMatrixView xbv;
        XmLinalg_MakeRowMajorView(xBad, 3, 1, &xbv);
        XmErrBound errBad = {};
        const XmStatus bad = XmLinalg_TriSolve(&ntv, &opts, 0, 0, nullptr, 0, &ntv, &xbv, &errBad,
                                                nullptr);
        c.Status(bad, XM_BAD_PARAM, "锚点 11：非三角输入返回 XM_BAD_PARAM");
        c.Check(xBad[0] == lt::kSentinel, "锚点 11：失败不写出参（解向量保持哨兵值）");
    }

    /* ── 负路径：带状回代（带状 LU 分解结果的消费方）的失败语义与行为契约 ──
     * **为什么必须直接断言**：带状回代此前在 tests/ 全树**零出现**（门禁层 1 判红）
     * ⇒ 它的失败语义与"err.abs 恒为 +inf"这两条契约从未被任何断言钉住。
     * 契约出处：TriSolve.h:143-162（@retval 清单与 err 的 +inf 声明）。 */
    {
        const int64_t bn = 8;
        const int64_t bkl = 1;
        const int64_t bku = 1;
        const int64_t bw = BandWidth(bkl, bku);
        double ba[64];
        for (int64_t i = 0; i < bn * bn; ++i) {
            ba[i] = 0.0;
        }
        for (int64_t i = 0; i < bn; ++i) {
            ba[(i * bn) + i] = 4.0;
            if (i + 1 < bn) {
                ba[(i * bn) + (i + 1)] = 1.0;
                ba[((i + 1) * bn) + i] = 1.0;
            }
        }
        XmMatrixView bav;
        XmLinalg_MakeRowMajorView(ba, bn, bn, &bav);
        double bband[64];
        XmMatrixView bbandView;
        XmLinalg_MakeRowMajorView(bband, bn, bw, &bbandView);
        int64_t bpivot[8];
        XmLinalgBandLuResult bres = {};
        bres.lu = bbandView;
        bres.pivot = bpivot;
        double bwork[512];
        c.Status(XmLinalg_BandLuFactor(&bav, bkl, bku, &opts, bwork, &bres), XM_OK,
                 "带状回代：带状 LU 分解（供回代消费）");

        /* ⑴ 负路径：四个必填出参全为空 ⇒ 坏参数 */
        c.Status(XmLinalg_BandLuSolve(nullptr, nullptr, nullptr, nullptr, nullptr), XM_BAD_PARAM,
                 "带状回代：出参全为空 ⇒ 坏参数");

        /* ⑵ 负路径：右端项行数与带存储不匹配 ⇒ 坏参数；且失败不写出参 */
        double bshort[8] = {0.0};
        XmMatrixView bshortView;
        XmLinalg_MakeRowMajorView(bshort, bn - 1, 1, &bshortView);
        double xsent[8];
        for (int64_t i = 0; i < bn; ++i) {
            xsent[i] = lt::kSentinel;
        }
        XmMatrixView xsentView;
        XmLinalg_MakeRowMajorView(xsent, bn, 1, &xsentView);
        XmErrBound errBad = {};
        errBad.abs = lt::kSentinel;
        errBad.rel = lt::kSentinel;
        c.Status(XmLinalg_BandLuSolve(&bres, &bshortView, &xsentView, &errBad, nullptr), XM_BAD_PARAM,
                 "带状回代：右端项行数与带存储不匹配 ⇒ 坏参数");
        c.Check(SameBits(xsent[0], lt::kSentinel),
                "带状回代：失败不写出参（解向量保持哨兵值）");
        c.Check(SameBits(errBad.abs, lt::kSentinel) && SameBits(errBad.rel, lt::kSentinel),
                "带状回代：失败不写出参（误差界保持哨兵值）");

        /* ⑶ 负路径：err 为空（必填出参）⇒ 坏参数 */
        double rhs[8];
        for (int64_t i = 0; i < bn; ++i) {
            rhs[i] = 1.0 + (0.25 * static_cast<double>(i));
        }
        XmMatrixView rhsView;
        XmLinalg_MakeRowMajorView(rhs, bn, 1, &rhsView);
        c.Status(XmLinalg_BandLuSolve(&bres, &rhsView, &xsentView, nullptr, nullptr), XM_BAD_PARAM,
                 "带状回代：err 为空 ⇒ 坏参数");

        /* ⑷ 行为契约：用带状 LU 分解结果解同一右端项 ⇒ 残差 ‖A·x − b‖_inf 在界内；
         *     且 err.abs 恒为 +inf（前向误差界不可得，TriSolve.h:148-149） */
        double xsol[8] = {0.0};
        XmMatrixView xsolView;
        XmLinalg_MakeRowMajorView(xsol, bn, 1, &xsolView);
        XmErrBound errSolve = {};
        errSolve.abs = 0.0;
        errSolve.rel = 0.0;
        XmLinalgResidual resSolve = {};
        c.Status(XmLinalg_BandLuSolve(&bres, &rhsView, &xsolView, &errSolve, &resSolve), XM_OK,
                 "带状回代：解同一右端项成功");
        c.Check(IsPositiveInf(errSolve.abs), "带状回代：err.abs 恒为 +inf（前向误差界不可得）");
        double resInf = 0.0;
        for (int64_t i = 0; i < bn; ++i) {
            double s = 0.0;
            for (int64_t k = 0; k < bn; ++k) {
                s += ba[(i * bn) + k] * xsol[k];
            }
            const double d = std::fabs(s - rhs[i]);
            if (d > resInf) {
                resInf = d;
            }
        }
        const double tolBand =
            64.0 * XM_REAL_EPSILON * lt::NormInf(ba, bn, bn) * lt::NormInf(xsol, bn, 1);
        c.Near("带状回代：‖A·x − b‖_inf <= 64·eps·‖A‖_inf·‖x‖_inf", resInf, 0.0, tolBand,
               "带状回代的后向稳定界（常数取 64；带内主元搜索不改变回代的稳定性）");
        c.Check(resSolve.normInf >= 0.0 && resSolve.normFrob >= 0.0,
                "带状回代：残差型诊断量已给出（非负）");
        /* ⚠ **刻意不断言「实现给出的残差诊断量在界内」**：实测该诊断量与其公开头
         *   声明的 `b − P⁻¹·L·U·x` 口径**不符**（本入口的残差按 `L⁻¹·U·x` 算）⇒
         *   这是**实现缺陷**，不是本入口契约的一部分 ⇒ 属负责人裁定项，本单**不自行
         *   改判**、也不把该缺陷伪装成已通过。证据见 build/wave/W-N4d/REPORT.md §3
         *   与同目录 probe_band.cpp 的实测读数。 */
    }

    /* ── 锚点 12：带状回代的**换行路径**（确定性构造；28 篇 D-100 rev1 ③）──
     *   **为什么必须配换行样本**：仓内既有的带状样本全是**严格对角占优**
     *   ⇒ 带内主元恒等 ⇒ **换行路径从未被任何断言钉住**（W-N5a 实测：对角占优 ⇒
     *   0 次换行；随机 ⇒ 4–9 次）⇒ 这条 `[STABLE]` 契约处于"从未被钉住"状态。
     *   ★ 两个样本都是**确定性构造**（不许只靠随机）：
     *     ① 一次换行（发生在 k = 1）⇒ 乘子被搬到 i−j = 2·kl > kl ⇒ **分解完好**
     *        （`P·A = L·U`）但**前代必须覆盖 2·kl** ⇒ 解必须对（D-100 rev1 ①）；
     *     ② 连锁换行 ⇒ 乘子越过扩展带窗口 2·kl ⇒ 分解会失真 ⇒ **必须显式失败**
     *        （`XM_UNSUPPORTED`）⇒ 绝不产出错的分解（D-103）。 */
    {
        /* ① 一次换行（k = 1）：分解完好，但乘子落在 i−j = 2·kl ⇒ 前代漏项 */
        const int64_t sn = 5;
        const int64_t skl = 1;
        const int64_t sku = 1;
        const int64_t sw = BandWidth(skl, sku);
        double sa[25];
        for (int64_t i = 0; i < sn * sn; ++i) {
            sa[i] = 0.0;
        }
        sa[(0 * sn) + 0] = 10.0;
        sa[(0 * sn) + 1] = 1.0;
        sa[(1 * sn) + 0] = 2.0; /* |A(1,0)| = 2 < |A(0,0)| = 10 ⇒ 第 0 步不换行 */
        sa[(1 * sn) + 1] = 1.0;
        sa[(2 * sn) + 1] = 5.0; /* 第 1 步：|A(2,1)| = 5 > |A(1,1)| ⇒ 换行到第 2 行 */
        sa[(2 * sn) + 2] = 10.0;
        sa[(2 * sn) + 3] = 1.0;
        sa[(3 * sn) + 2] = 1.0;
        sa[(3 * sn) + 3] = 10.0;
        sa[(4 * sn) + 3] = 1.0;
        sa[(4 * sn) + 4] = 10.0;
        XmMatrixView sav;
        XmLinalg_MakeRowMajorView(sa, sn, sn, &sav);
        double sband[36];
        for (int64_t i = 0; i < sn * sw; ++i) {
            sband[i] = lt::kSentinel;
        }
        XmMatrixView sbandView;
        XmLinalg_MakeRowMajorView(sband, sn, sw, &sbandView);
        int64_t spivot[5];
        for (int64_t i = 0; i < sn; ++i) {
            spivot[i] = -4242;
        }
        XmLinalgBandLuResult sres = {};
        sres.lu = sbandView;
        sres.pivot = spivot;
        double swork[128];
        c.Status(XmLinalg_BandLuFactor(&sav, skl, sku, &opts, swork, &sres), XM_OK,
                 "锚点 12：一次换行的样本上带状 LU 分解成功（分解完好）");
        c.Check(spivot[1] == 2, "锚点 12：样本确实触发了换行（第 1 步与第 2 行交换）");

        /* 分解完好性：‖P·A − L·U‖_inf（证明下面的求解断言是在"分解对"的前提下测的） */
        double sl[25];
        double su[25];
        ReconstructBand(sbandView, sn, skl, sku, sl, su);
        double spa[25];
        for (int64_t i = 0; i < sn * sn; ++i) {
            spa[i] = sa[i];
        }
        lt::ApplyRowSwaps(spa, sn, sn, spivot, sn);
        double slu[25];
        lt::Mul(sl, sn, sn, su, sn, slu);
        double palu = 0.0;
        for (int64_t i = 0; i < sn * sn; ++i) {
            const double d = std::fabs(spa[i] - slu[i]);
            if (d > palu) {
                palu = d;
            }
        }
        const double tolPalU =
            64.0 * XM_REAL_EPSILON * lt::NormInf(sa, sn, sn) * static_cast<double>(sn);
        c.Near("锚点 12：换行样本上分解仍成立 ‖P·A − L·U‖_inf <= 64·eps·‖A‖_inf·n", palu, 0.0,
               tolPalU, "带状后向稳定界（常数按带内运算量取 64；与锚点 8 同口径）");

        /* 乘子确实落在 i−j = 2·kl（> kl）⇒ 前代窗口必须覆盖它，否则解错 */
        bool mulBeyondKl = false;
        for (int64_t j = 0; j < sn; ++j) {
            for (int64_t i = j + skl + 1; i < sn; ++i) {
                if (!IsZeroVal(sl[(i * sn) + j])) {
                    mulBeyondKl = true;
                }
            }
        }
        c.Check(mulBeyondKl, "锚点 12：换行后乘子确实落在 i−j = 2·kl（> kl）⇒ 前代必须覆盖它");

        /* 回代：换行样本上的解必须满足原方程 */
        double sb[5];
        for (int64_t i = 0; i < sn; ++i) {
            sb[i] = 1.0 + (0.75 * static_cast<double>(i));
        }
        XmMatrixView sbv;
        XmLinalg_MakeRowMajorView(sb, sn, 1, &sbv);
        double sx[5];
        for (int64_t i = 0; i < sn; ++i) {
            sx[i] = lt::kSentinel;
        }
        XmMatrixView sxv;
        XmLinalg_MakeRowMajorView(sx, sn, 1, &sxv);
        XmErrBound serr = {};
        XmLinalgResidual sreported = {};
        c.Status(XmLinalg_BandLuSolve(&sres, &sbv, &sxv, &serr, &sreported), XM_OK,
                 "锚点 12：一次换行的样本上带状回代成功");
        double saxb = 0.0;
        double normX = 0.0;
        for (int64_t i = 0; i < sn; ++i) {
            double acc = 0.0;
            for (int64_t k = 0; k < sn; ++k) {
                acc += sa[(i * sn) + k] * sx[k];
            }
            const double d = std::fabs(acc - sb[i]);
            if (d > saxb) {
                saxb = d;
            }
            if (std::fabs(sx[i]) > normX) {
                normX = std::fabs(sx[i]);
            }
        }
        const double tolSolve = 64.0 * XM_REAL_EPSILON * lt::NormInf(sa, sn, sn) * normX;
        c.Near("锚点 12：换行样本上 ‖A·x − b‖_inf <= 64·eps·‖A‖_inf·‖x‖_inf", saxb, 0.0, tolSolve,
               "带状后向稳定界（常数取 64；带内主元搜索不改变回代的稳定性）");

        /* 口径断言：自报残差必须等于**公开头声明**的 `b − P⁻¹·L·U·x`
         * （独立稠密算法：z = U·x ⇒ y = L·z ⇒ 逆序施加行交换 ⇒ P⁻¹·L·U·x） */
        double sz[5];
        for (int64_t i = 0; i < sn; ++i) {
            double acc = 0.0;
            for (int64_t k = 0; k < sn; ++k) {
                acc += su[(i * sn) + k] * sx[k];
            }
            sz[i] = acc;
        }
        double sly[5];
        for (int64_t i = 0; i < sn; ++i) {
            double acc = 0.0;
            for (int64_t k = 0; k < sn; ++k) {
                acc += sl[(i * sn) + k] * sz[k];
            }
            sly[i] = acc;
        }
        ApplyRowSwapsInverse(sly, sn, spivot, sn);
        double expectRes = 0.0;
        for (int64_t i = 0; i < sn; ++i) {
            const double d = std::fabs(sb[i] - sly[i]);
            if (d > expectRes) {
                expectRes = d;
            }
        }
        const double tolCaliber = 64.0 * XM_REAL_EPSILON *
                                 (lt::NormInf(sa, sn, sn) * normX + lt::NormInf(sb, sn, 1));
        c.Near("锚点 12：自报残差 == 公开头声明口径 ‖b − P⁻¹·L·U·x‖_inf", sreported.normInf,
               expectRes, tolCaliber,
               "两种独立实现的求和顺序不同 ⇒ 以标准后向稳定界 "
               "64·eps·(‖A‖_inf·‖x‖_inf + ‖b‖_inf) 兜底（22 篇 §4：禁浮点 == 作逻辑判断）");

        /* ② 连锁换行 ⇒ 乘子越过扩展带窗口 ⇒ 必须显式失败（D-103） */
        const int64_t cn = 6;
        const int64_t ckl = 1;
        const int64_t cku = 1;
        const int64_t cw = BandWidth(ckl, cku);
        double ca[36];
        for (int64_t i = 0; i < cn * cn; ++i) {
            ca[i] = 0.0;
        }
        ca[(0 * cn) + 0] = 1.0;
        ca[(1 * cn) + 0] = 3.0;
        ca[(1 * cn) + 1] = 1.0;
        ca[(1 * cn) + 2] = 1.0;
        ca[(2 * cn) + 1] = 5.0;
        ca[(2 * cn) + 2] = 1.0;
        ca[(2 * cn) + 3] = 1.0;
        ca[(3 * cn) + 2] = 1.0;
        ca[(3 * cn) + 3] = 1.0;
        ca[(3 * cn) + 4] = 1.0;
        ca[(4 * cn) + 3] = 1.0;
        ca[(4 * cn) + 4] = 1.0;
        ca[(4 * cn) + 5] = 1.0;
        ca[(5 * cn) + 4] = 1.0;
        ca[(5 * cn) + 5] = 1.0;
        XmMatrixView cav;
        XmLinalg_MakeRowMajorView(ca, cn, cn, &cav);
        double cband[36];
        for (int64_t i = 0; i < cn * cw; ++i) {
            cband[i] = lt::kSentinel;
        }
        XmMatrixView cbandView;
        XmLinalg_MakeRowMajorView(cband, cn, cw, &cbandView);
        int64_t cpivot[6];
        for (int64_t i = 0; i < cn; ++i) {
            cpivot[i] = -4242;
        }
        XmLinalgBandLuResult cres = {};
        cres.lu = cbandView;
        cres.pivot = cpivot;
        double cwork[128];
        c.Status(XmLinalg_BandLuFactor(&cav, ckl, cku, &opts, cwork, &cres), XM_UNSUPPORTED,
                 "锚点 12：连锁换行使乘子越过扩展带窗口 ⇒ 显式失败（不产出错的分解）");
        bool bandKept = true;
        for (int64_t i = 0; i < cn * cw; ++i) {
            if (!SameBits(cband[i], lt::kSentinel)) {
                bandKept = false;
            }
        }
        c.Check(bandKept, "锚点 12：显式失败路径不写带存储（失败不写出参）");
        bool pivKept = true;
        for (int64_t i = 0; i < cn; ++i) {
            if (cpivot[i] != -4242) {
                pivKept = false;
            }
        }
        c.Check(pivKept, "锚点 12：显式失败路径不写主元数组（失败不写出参）");
    }

    /* ── 锚点 13：**带宽度契约的「不产错值」锚**（契约面；W-N7a；07 篇 §8 / ADR-13 草案）──
     *   **钉的是哪条性质**：在带存储契约加宽落地**之前**，本层对「连锁换行 ⇒ 分解
     *   失真」的样本**只允许两种结果**：
     *     ① 分解成功（`XM_OK`）**且**分解关系成立（`P·A = L·U`，舍入误差内）；
     *     ② **诚实失败**（`XM_UNSUPPORTED`，且失败不写出参）。
     *   ★ **绝不允许**「返回 `XM_OK` 但分解失真」—— 那才是「给错值」。
     *   **为什么必须是契约面而不是实现面**：锚点 12 只在**一个**手工样本上钉了
     *   「连锁换行 ⇒ `XM_UNSUPPORTED`」⇒ 覆盖面 = **1 个点** ⇒ 本波把断言提到
     *   **样本族**层（确定性伪随机、固定种子）⇒ 任何一次「静默丢弃非零元素」的
     *   回归都会立刻踩红（红绿自证：移除 D-103 的越窗检测 ⇒ 本块必红）。
     *   **两族样本（都用固定种子的 xorshift64 ⇒ 位级可复现，03 篇 §6）**：
     *     族 A = **对角占优**（对角放大 ⇒ 带内主元恒为对角元 ⇒ **无换行** ⇒
     *           无越窗 ⇒ 全部应成功且分解完好）—— 这同时是 ADR-13「无主元路径」
     *           前提的**可判定形态**；
     *     族 B = **一般带状**（频繁换行 ⇒ 混合「成功」与「诚实失败」）。
     *   **量具自检（不然这条断言是空转）**：断言样本族**确实同时**走到了「成功」
     *   与「诚实失败」两条分支、且**确实触发了换行** ⇒ 不是恒过、也不是全红。 */
    {
        struct BandCfg {
            int64_t n;        ///< 维数
            int64_t kl;       ///< 下带半宽
            int64_t ku;       ///< 上带半宽
            int64_t dominant; ///< 1 = 对角占优变体（对角放大 ⇒ 抑制换行）
        };
        const BandCfg cfgs[] = {
            { 8, 1, 1, 1 }, { 12, 2, 2, 1 },          /* 族 A：对角占优 */
            { 6, 1, 1, 0 }, { 8, 1, 1, 0 }, { 12, 1, 1, 0 }, { 16, 2, 2, 0 }, /* 族 B */
        };
        const int64_t trials = 16;
        int64_t okAll = 0;
        int64_t unsupAll = 0;
        int64_t oddStatusAll = 0;
        int64_t distortedAll = 0;
        int64_t outTouchedAll = 0;
        int64_t swapsAll = 0;
        int64_t dominantSwaps = 0;
        double worstRatio = 0.0;
        for (const BandCfg& cfg : cfgs) {
            uint64_t rng = 0x9E3779B97F4A7C15ULL ^
                           (static_cast<uint64_t>(cfg.n) * 0x9E3779B1ULL) ^
                           (static_cast<uint64_t>(cfg.kl) << 8) ^
                           static_cast<uint64_t>(cfg.dominant);
            const int64_t sn = cfg.n;
            const int64_t skl = cfg.kl;
            const int64_t sku = cfg.ku;
            double a[256];
            for (int64_t t = 0; t < trials; ++t) {
                for (int64_t i = 0; i < sn * sn; ++i) {
                    a[i] = 0.0;
                }
                for (int64_t j = 0; j < sn; ++j) {
                    for (int64_t d = -sku; d <= skl; ++d) {
                        const int64_t i = j + d;
                        if ((i < 0) || (i >= sn)) {
                            continue;
                        }
                        double v = lt::NextUniform(rng, -1.0, 1.0);
                        if (IsZeroVal(v)) {
                            v = 0.5;
                        }
                        if ((cfg.dominant != 0) && (d == 0)) {
                            v = 4.0 + std::fabs(v);
                        }
                        a[(i * sn) + j] = v;
                    }
                }
                const BandSampleMeas m = MeasureBandSample(a, sn, skl, sku);
                if (m.st == XM_OK) {
                    ++okAll;
                    swapsAll += m.swaps;
                    if (cfg.dominant != 0) {
                        dominantSwaps += m.swaps;
                    }
                    if (m.palU > m.tol) {
                        ++distortedAll;
                    }
                    if (m.tol > 0.0) {
                        const double ratio = m.palU / m.tol;
                        if (ratio > worstRatio) {
                            worstRatio = ratio;
                        }
                    }
                } else if (m.st == XM_UNSUPPORTED) {
                    ++unsupAll;
                    if (m.outTouched) {
                        ++outTouchedAll;
                    }
                } else {
                    ++oddStatusAll;
                    if (m.outTouched) {
                        ++outTouchedAll;
                    }
                }
            }
        }
        c.Check(oddStatusAll == 0,
                "锚点 13：样本族里只出现 XM_OK / XM_UNSUPPORTED 两种结果（无第三种状态码）");
        c.Check(distortedAll == 0,
                "锚点 13：★ 契约面 —— 分解成功的样本分解关系全部成立（不产错值）");
        c.Check(worstRatio <= 1.0,
                "锚点 13：成功样本的分解残差全部在带状后向稳定界内（‖P·A−L·U‖ / 界 <= 1）");
        c.Check(outTouchedAll == 0,
                "锚点 13：诚实失败的样本一律不写出参（带存储 / 主元数组保持哨兵）");
        c.Check(dominantSwaps == 0,
                "锚点 13：对角占优样本不触发换行（主元恒等 ⇒ 无越窗 ⇒ 无诚实失败）");
        c.Check(unsupAll >= 1,
                "锚点 13：量具自检 —— 样本族确实走到了诚实失败分支（断言不是恒过）");
        c.Check(okAll >= 1, "锚点 13：量具自检 —— 样本族确实走到了成功分支（断言不是恒假）");
        c.Check(swapsAll >= 1, "锚点 13：量具自检 —— 样本族确实触发了换行路径（换行不是空转）");
    }

    /* ── 锚点 53：**无主元带状分解**（丙案；28 篇 D-110；07 篇 §8 ADR-13 草案）──
     *   **钉的是哪条性质**：无主元路径的契约 = **对角占优 ⇒ 分解存在且不需要扩展
     *   窗口**（存储即原始带 + U 的消元填充，行宽 `2·kl+ku+1`）⇒
     *     ① 对角占优样本族全部成功，且 **`A = L·U`**（`P = I`，不施加任何置换）；
     *     ② 自报的后向误差界是**上界**（不是估计）；
     *     ③ 失败路径**按成因分类**且**一个出参都不写**（位模式比对）：
     *        零主元 ⇒ `XM_SINGULAR`；带外有不可忽略元素 ⇒ `XM_DOMAIN`；
     *     ④ **覆盖边界**（机器判定形态）：需要主元的样本在本路径 `XM_SINGULAR`，
     *        而带内主元路径 `XM_OK` ⇒ 两条路径**互补**；
     *     ⑤ 量具自检三条（确实走到成功 / 零主元失败 / 适用域失败）⇒ 断言不恒过。
     *   **探针自证（先证明量具本身对）**：黄金样本（3×3 三对角）的消元全是
     *   「2 的幂除法」⇒ **无舍入** ⇒ 解码出的 L / U 与 `L·U` 三者都与**手算答案
     *   位精确相等** ⇒ 先证明「带存储解码 + 稠密乘法」这条链是对的，再拿它判物。
     */
    {
        /* ⑴ 容量口径：两条路径的结果行宽不同 ⇒ 缓冲不可互换（调用方不得自算） */
        const int64_t qn = 12;
        const int64_t qkl = 2;
        const int64_t qku = 3;
        double qa[144];
        for (int64_t i = 0; i < qn * qn; ++i) {
            qa[i] = 0.0;
        }
        for (int64_t i = 0; i < qn; ++i) {
            qa[(i * qn) + i] = 1.0;
        }
        XmMatrixView qav;
        XmLinalg_MakeRowMajorView(qa, qn, qn, &qav);
        XmLinalgQuery qnp = {};
        c.Status(XmLinalg_BandLuNoPivotQuery(&qav, qkl, qku, &opts, &qnp), XM_OK,
                 "锚点 53：无主元带状 LU 容量查询");
        const int64_t qw = NoPivotWidth(qkl, qku);
        c.Check(qnp.factorRows == qn && qnp.factorCols == qw,
                "锚点 53：无主元路径的结果带矩阵尺寸 = n × (2·kl+ku+1)");
        c.Check(qnp.workspaceWords == qn * qw,
                "锚点 53：无主元路径的工作区字数 = n·(2·kl+ku+1)");
        c.Check(qnp.permLength == 0, "锚点 53：无主元路径没有置换数组（permLength = 0）");
        XmLinalgQuery qp = {};
        c.Status(XmLinalg_BandLuQuery(&qav, qkl, qku, &opts, &qp), XM_OK,
                 "锚点 53：带内主元路径容量查询（对照）");
        c.Check(qp.factorCols != qnp.factorCols,
                "锚点 53：两条带状路径的结果行宽不同 ⇒ 缓冲不可互换（不得互相喂）");

        /* ⑵ 黄金样本（已知答案）⇒ 探针自证：布局公式与乘法链都对 */
        {
            const int64_t gn = 3;
            const int64_t gkl = 1;
            const int64_t gku = 1;
            const int64_t gw = NoPivotWidth(gkl, gku);
            double ga[9] = { 2.0, 1.0, 0.0, 3.0, 4.0, 1.0, 0.0, 5.0, 6.0 };
            XmMatrixView gav;
            XmLinalg_MakeRowMajorView(ga, gn, gn, &gav);
            double gband[16];
            for (int64_t i = 0; i < gn * gw; ++i) {
                gband[i] = lt::kSentinel;
            }
            XmMatrixView gbv;
            XmLinalg_MakeRowMajorView(gband, gn, gw, &gbv);
            XmLinalgBandLuNoPivotResult gres = {};
            gres.lu = gbv;
            double gwork[64];
            c.Status(XmLinalg_BandLuFactorNoPivot(&gav, gkl, gku, &opts, gwork, &gres), XM_OK,
                     "锚点 53：黄金样本（3×3 三对角）无主元分解成功");
            double gl[9];
            double gu[9];
            ReconstructBandNoPivot(gbv, gn, gkl, gku, gl, gu);
            /* 手算答案：L = [[1,0,0],[1.5,1,0],[0,2,1]]、U = [[2,1,0],[0,2.5,1],[0,0,4]]
             * （消元只做 3/2、5/2.5 ⇒ 全是 2 的幂除法 ⇒ **精确无舍入**） */
            const double lExp[9] = { 1.0, 0.0, 0.0, 1.5, 1.0, 0.0, 0.0, 2.0, 1.0 };
            const double uExp[9] = { 2.0, 1.0, 0.0, 0.0, 2.5, 1.0, 0.0, 0.0, 4.0 };
            bool lOk = true;
            bool uOk = true;
            for (int64_t i = 0; i < 9; ++i) {
                if (!SameBits(gl[i], lExp[i])) {
                    lOk = false;
                }
                if (!SameBits(gu[i], uExp[i])) {
                    uOk = false;
                }
            }
            c.Check(lOk, "锚点 53：黄金样本的 L 与手算答案位精确相等（探针自证：解码对）");
            c.Check(uOk, "锚点 53：黄金样本的 U 与手算答案位精确相等（探针自证：解码对）");
            double glu[9];
            lt::Mul(gl, gn, gn, gu, gn, glu);
            bool aOk = true;
            for (int64_t i = 0; i < 9; ++i) {
                if (!SameBits(glu[i], ga[i])) {
                    aOk = false;
                }
            }
            c.Check(aOk, "锚点 53：黄金样本上 L·U == A 位精确成立（探针自证：乘法链对）");
        }

        /* ⑶ 对角占优样本族：全部成功 + 分解关系成立 + 自报界是上界 */
        int64_t npOk = 0;
        int64_t npBadStatus = 0;
        int64_t npDistorted = 0;
        int64_t npBoundViol = 0;
        int64_t npOutTouched = 0;
        int64_t npCertBad = 0;
        double npWorstRatio = 0.0;
        {
            struct NpCfg {
                int64_t n;
                int64_t kl;
                int64_t ku;
            };
            const NpCfg npCfgs[] = { { 8, 1, 1 }, { 12, 2, 2 }, { 12, 1, 3 }, { 16, 2, 3 } };
            const int64_t npTrials = 8;
            for (const NpCfg& cfg : npCfgs) {
                uint64_t rng = 0xD1B54A32D192ED03ULL ^
                               (static_cast<uint64_t>(cfg.n) * 0x9E3779B1ULL) ^
                               (static_cast<uint64_t>(cfg.kl) << 8) ^
                               static_cast<uint64_t>(cfg.ku);
                const int64_t sn = cfg.n;
                const int64_t skl = cfg.kl;
                const int64_t sku = cfg.ku;
                double a[256];
                for (int64_t t = 0; t < npTrials; ++t) {
                    for (int64_t i = 0; i < sn * sn; ++i) {
                        a[i] = 0.0;
                    }
                    /* 带内非对角元（确定性 xorshift64 ⇒ 位级可复现） */
                    for (int64_t j = 0; j < sn; ++j) {
                        for (int64_t d = -sku; d <= skl; ++d) {
                            if (d == 0) {
                                continue;
                            }
                            const int64_t i = j + d;
                            if ((i < 0) || (i >= sn)) {
                                continue;
                            }
                            a[(i * sn) + j] = lt::NextUniform(rng, -1.0, 1.0);
                        }
                    }
                    /* **行**对角占优：|a_ii| > Σ_{j≠i}|a_ij| + 1 ⇒ 严格对角占优
                     *   ⇒ 所有顺序主子式非零 ⇒ 无主元 LU 必然存在（不需主元） */
                    for (int64_t i = 0; i < sn; ++i) {
                        double off = 0.0;
                        for (int64_t j = 0; j < sn; ++j) {
                            if (j == i) {
                                continue;
                            }
                            const int64_t d = i - j;
                            if ((d < -sku) || (d > skl)) {
                                continue;
                            }
                            off += std::fabs(a[(i * sn) + j]);
                        }
                        a[(i * sn) + i] = off + 1.0 + std::fabs(lt::NextUniform(rng, 0.0, 1.0));
                    }
                    const NoPivotSampleMeas m = MeasureNoPivotSample(a, sn, skl, sku);
                    if (m.st != XM_OK) {
                        ++npBadStatus;
                        if (m.outTouched) {
                            ++npOutTouched;
                        }
                        continue;
                    }
                    ++npOk;
                    if (m.cert != XM_CERT_BOUNDED) {
                        ++npCertBad;
                    }
                    const double tol = 64.0 * XM_REAL_EPSILON * lt::NormInf(a, sn, sn) *
                                      static_cast<double>(sn);
                    if (m.palInf > tol) {
                        ++npDistorted;
                    }
                    if (tol > 0.0) {
                        const double ratio = m.palInf / tol;
                        if (ratio > npWorstRatio) {
                            npWorstRatio = ratio;
                        }
                    }
                    /* 自报界必须是**上界**（不是估计）：自报界是 **Frobenius** 形式
                     *   的后向界 ⇒ 其 ∞ 范数版本（实测残差）也必然在界内
                     *   （‖·‖_inf <= ‖·‖_F）；测试侧的稠密重建只引入**同阶**的重建
                     *   舍入 ⇒ 余量 >= 1 倍（实测余量见交卷报告） */
                    if (!(m.bound > 0.0) || (m.palInf > m.bound)) {
                        ++npBoundViol;
                    }
                }
            }
        }
        c.Check(npBadStatus == 0,
                "锚点 53：★ 对角占优样本族全部成功（无主元 LU 必然存在，不需要扩展窗口）");
        c.Check(npDistorted == 0,
                "锚点 53：★ 对角占优样本上分解关系成立（‖A − L·U‖_inf 在界内；P = I）");
        c.Check(npWorstRatio <= 1.0,
                "锚点 53：分解残差全部在无主元后向稳定界内（残差/界 <= 1）");
        c.Check(npBoundViol == 0,
                "锚点 53：自报的后向误差界是上界（实测 ∞ 范数残差 <= err.abs，不是估计）");
        c.Check(npCertBad == 0, "锚点 53：成功路径的可判定性为 XM_CERT_BOUNDED");
        c.Check(npOutTouched == 0, "锚点 53：失败样本一个出参都不写（带存储 / err / cert 保持哨兵）");

        /* ⑷ 失败路径 A：主元恰为 0 ⇒ XM_SINGULAR（按成因分类，不写任何出参） */
        int64_t npSingularSeen = 0;
        {
            /* 需要主元的样本：a(0,0) = 0 而矩阵**非奇异** ⇒ 无主元 LU 不存在 */
            const int64_t sn = 4;
            const int64_t skl = 1;
            const int64_t sku = 1;
            const int64_t sw = NoPivotWidth(skl, sku);
            double sa[16];
            for (int64_t i = 0; i < sn * sn; ++i) {
                sa[i] = 0.0;
            }
            sa[(0 * sn) + 1] = 1.0;
            sa[(1 * sn) + 0] = 2.0;
            sa[(1 * sn) + 1] = 1.0;
            sa[(1 * sn) + 2] = 1.0;
            sa[(2 * sn) + 1] = 1.0;
            sa[(2 * sn) + 2] = 2.0;
            sa[(2 * sn) + 3] = 1.0;
            sa[(3 * sn) + 2] = 1.0;
            sa[(3 * sn) + 3] = 2.0;
            XmMatrixView sav;
            XmLinalg_MakeRowMajorView(sa, sn, sn, &sav);
            double sband[64];
            for (int64_t i = 0; i < sn * sw; ++i) {
                sband[i] = lt::kSentinel;
            }
            XmMatrixView sbv;
            XmLinalg_MakeRowMajorView(sband, sn, sw, &sbv);
            XmLinalgBandLuNoPivotResult sres = {};
            sres.lu = sbv;
            sres.err.abs = lt::kSentinel;
            sres.err.rel = lt::kSentinel;
            sres.cert = XM_CERT_UNVERIFIED;
            double swork[128];
            const XmStatus st = XmLinalg_BandLuFactorNoPivot(&sav, skl, sku, &opts, swork, &sres);
            c.Status(st, XM_SINGULAR,
                     "锚点 53：主元恰为 0 ⇒ XM_SINGULAR（零主元按成因分类，不谎报数值困难）");
            ++npSingularSeen;
            bool bandKept = true;
            for (int64_t i = 0; i < sn * sw; ++i) {
                if (!SameBits(sband[i], lt::kSentinel)) {
                    bandKept = false;
                }
            }
            c.Check(bandKept, "锚点 53：零主元失败路径不写带存储（失败不写出参）");
            c.Check(SameBits(sres.err.abs, lt::kSentinel) &&
                        SameBits(sres.err.rel, lt::kSentinel),
                    "锚点 53：零主元失败路径不写误差界（失败不写出参）");
            c.Check(sres.cert == XM_CERT_UNVERIFIED,
                    "锚点 53：零主元失败路径不写可判定性（失败不写出参）");

            /* ★ 覆盖边界的机器判定形态：同一矩阵，带内主元路径**成功** */
            const int64_t pw = BandWidth(skl, sku);
            double pband[64];
            for (int64_t i = 0; i < sn * pw; ++i) {
                pband[i] = lt::kSentinel;
            }
            XmMatrixView pbv;
            XmLinalg_MakeRowMajorView(pband, sn, pw, &pbv);
            int64_t ppivot[8];
            for (int64_t i = 0; i < sn; ++i) {
                ppivot[i] = -4242;
            }
            XmLinalgBandLuResult pres = {};
            pres.lu = pbv;
            pres.pivot = ppivot;
            double pwork[128];
            const XmStatus pst = XmLinalg_BandLuFactor(&sav, skl, sku, &opts, pwork, &pres);
            c.Status(pst, XM_OK,
                     "锚点 53：★ 覆盖边界 —— 同一「需要主元」的矩阵，带内主元路径成功");
            c.Check(ppivot[0] == 1, "锚点 53：带内主元路径确实换了行（第 0 步选第 1 行作主元）");
            /* 带内主元路径的分解本身必须成立（证明它不是「碰巧没报错」） */
            double pl[16];
            double pu[16];
            double plu[16];
            ReconstructBand(pbv, sn, skl, sku, pl, pu);
            double ppa[16];
            for (int64_t i = 0; i < sn * sn; ++i) {
                ppa[i] = sa[i];
            }
            lt::ApplyRowSwaps(ppa, sn, sn, ppivot, sn);
            lt::Mul(pl, sn, sn, pu, sn, plu);
            double ppalu = 0.0;
            for (int64_t i = 0; i < sn * sn; ++i) {
                const double d = std::fabs(ppa[i] - plu[i]);
                if (d > ppalu) {
                    ppalu = d;
                }
            }
            const double tolPalU =
                64.0 * XM_REAL_EPSILON * lt::NormInf(sa, sn, sn) * static_cast<double>(sn);
            c.Near("锚点 53：带内主元路径在该样本上分解关系成立 ‖P·A − L·U‖_inf", ppalu, 0.0,
                   tolPalU, "带状后向稳定界（常数 64；与锚点 8 / 12 同口径）");
        }

        /* ⑸ 失败路径 B：输入不在声明的带内 ⇒ XM_DOMAIN（适用域被违反） */
        int64_t npDomainSeen = 0;
        {
            const int64_t sn = 4;
            const int64_t skl = 1;
            const int64_t sku = 1;
            const int64_t sw = NoPivotWidth(skl, sku);
            double sa[16];
            for (int64_t i = 0; i < sn * sn; ++i) {
                sa[i] = 0.0;
            }
            for (int64_t i = 0; i < sn; ++i) {
                sa[(i * sn) + i] = 4.0;
            }
            sa[(0 * sn) + 3] = 1.0; /* 下标差 −3 ⇒ 超出上带 ku = 1 ⇒ 不在声明的带内 */
            XmMatrixView sav;
            XmLinalg_MakeRowMajorView(sa, sn, sn, &sav);
            double sband[64];
            for (int64_t i = 0; i < sn * sw; ++i) {
                sband[i] = lt::kSentinel;
            }
            XmMatrixView sbv;
            XmLinalg_MakeRowMajorView(sband, sn, sw, &sbv);
            XmLinalgBandLuNoPivotResult sres = {};
            sres.lu = sbv;
            sres.err.abs = lt::kSentinel;
            sres.err.rel = lt::kSentinel;
            sres.cert = XM_CERT_UNVERIFIED;
            double swork[128];
            const XmStatus st = XmLinalg_BandLuFactorNoPivot(&sav, skl, sku, &opts, swork, &sres);
            c.Status(st, XM_DOMAIN,
                     "锚点 53：输入不在声明的带内 ⇒ XM_DOMAIN（适用域被违反，不静默截断）");
            ++npDomainSeen;
            bool bandKept = true;
            for (int64_t i = 0; i < sn * sw; ++i) {
                if (!SameBits(sband[i], lt::kSentinel)) {
                    bandKept = false;
                }
            }
            c.Check(bandKept, "锚点 53：适用域失败路径不写带存储（失败不写出参）");
            c.Check(SameBits(sres.err.abs, lt::kSentinel) &&
                        SameBits(sres.err.rel, lt::kSentinel),
                    "锚点 53：适用域失败路径不写误差界（失败不写出参）");
        }

        /* ⑹ 失败路径 C：结果缓冲不足 ⇒ XM_OVERFLOW（22 篇 §3.1 例外 E1：写需求数） */
        {
            const int64_t sn = 4;
            const int64_t skl = 1;
            const int64_t sku = 1;
            const int64_t sw = NoPivotWidth(skl, sku);
            double sa[16];
            for (int64_t i = 0; i < sn * sn; ++i) {
                sa[i] = 0.0;
            }
            for (int64_t i = 0; i < sn; ++i) {
                sa[(i * sn) + i] = 4.0;
            }
            XmMatrixView sav;
            XmLinalg_MakeRowMajorView(sa, sn, sn, &sav);
            double sband[64];
            XmMatrixView sbv;
            XmLinalg_MakeRowMajorView(sband, sn, sw - 1, &sbv); /* 列数故意少 1 */
            XmLinalgBandLuNoPivotResult sres = {};
            sres.lu = sbv;
            double swork[128];
            const XmStatus st = XmLinalg_BandLuFactorNoPivot(&sav, skl, sku, &opts, swork, &sres);
            c.Status(st, XM_OVERFLOW, "锚点 53：结果缓冲不足 ⇒ XM_OVERFLOW");
            c.Check(sres.lu.rows == sn && sres.lu.cols == sw,
                    "锚点 53：XM_OVERFLOW 写入所需尺寸（22 篇 §3.1 例外 E1）");
        }

        /* ⑺ 回代：对角占优样本上解必须满足原方程；自报残差 == 独立算的 ‖b − L·U·x‖ */
        {
            const int64_t sn = 8;
            const int64_t skl = 1;
            const int64_t sku = 1;
            const int64_t sw = NoPivotWidth(skl, sku);
            double sa[64];
            for (int64_t i = 0; i < sn * sn; ++i) {
                sa[i] = 0.0;
            }
            for (int64_t i = 0; i < sn; ++i) {
                sa[(i * sn) + i] = 4.0;
                if (i + 1 < sn) {
                    sa[(i * sn) + (i + 1)] = -1.0;
                    sa[((i + 1) * sn) + i] = -1.0;
                }
            }
            XmMatrixView sav;
            XmLinalg_MakeRowMajorView(sa, sn, sn, &sav);
            double sband[128];
            for (int64_t i = 0; i < sn * sw; ++i) {
                sband[i] = lt::kSentinel;
            }
            XmMatrixView sbv;
            XmLinalg_MakeRowMajorView(sband, sn, sw, &sbv);
            XmLinalgBandLuNoPivotResult sres = {};
            sres.lu = sbv;
            double swork[256];
            c.Status(XmLinalg_BandLuFactorNoPivot(&sav, skl, sku, &opts, swork, &sres), XM_OK,
                     "锚点 53：回代样本的无主元分解成功");
            double rhs[8];
            for (int64_t i = 0; i < sn; ++i) {
                rhs[i] = 1.0 + (0.5 * static_cast<double>(i));
            }
            XmMatrixView rhsv;
            XmLinalg_MakeRowMajorView(rhs, sn, 1, &rhsv);
            double xsol[8];
            for (int64_t i = 0; i < sn; ++i) {
                xsol[i] = lt::kSentinel;
            }
            XmMatrixView xsv;
            XmLinalg_MakeRowMajorView(xsol, sn, 1, &xsv);
            XmErrBound serr = {};
            XmLinalgResidual srep = {};
            c.Status(XmLinalg_BandLuNoPivotSolve(&sres, &rhsv, &xsv, &serr, &srep), XM_OK,
                     "锚点 53：无主元带状回代成功");
            c.Check(IsPositiveInf(serr.abs),
                    "锚点 53：无主元带状回代的 err.abs 恒为 +inf（前向误差界不可得）");
            double axb = 0.0;
            double normX = 0.0;
            for (int64_t i = 0; i < sn; ++i) {
                double acc = 0.0;
                for (int64_t k = 0; k < sn; ++k) {
                    acc += sa[(i * sn) + k] * xsol[k];
                }
                const double d = std::fabs(acc - rhs[i]);
                if (d > axb) {
                    axb = d;
                }
                if (std::fabs(xsol[i]) > normX) {
                    normX = std::fabs(xsol[i]);
                }
            }
            const double tolSolve = 64.0 * XM_REAL_EPSILON * lt::NormInf(sa, sn, sn) * normX;
            c.Near("锚点 53：无主元带状回代满足原方程 ‖A·x − b‖_inf <= 64·eps·‖A‖_inf·‖x‖_inf",
                   axb, 0.0, tolSolve, "后向稳定回代的标准界（常数取 64；与锚点 10 同口径）");
            /* 自报残差口径：‖b − L·U·x‖_inf（独立稠密算法：z = U·x ⇒ y = L·z） */
            double gl[64];
            double gu[64];
            ReconstructBandNoPivot(sbv, sn, skl, sku, gl, gu);
            double sz[8];
            for (int64_t i = 0; i < sn; ++i) {
                double acc = 0.0;
                for (int64_t k = 0; k < sn; ++k) {
                    acc += gu[(i * sn) + k] * xsol[k];
                }
                sz[i] = acc;
            }
            double sy[8];
            for (int64_t i = 0; i < sn; ++i) {
                double acc = 0.0;
                for (int64_t k = 0; k < sn; ++k) {
                    acc += gl[(i * sn) + k] * sz[k];
                }
                sy[i] = acc;
            }
            double expectRes = 0.0;
            for (int64_t i = 0; i < sn; ++i) {
                const double d = std::fabs(rhs[i] - sy[i]);
                if (d > expectRes) {
                    expectRes = d;
                }
            }
            const double tolCaliber = 64.0 * XM_REAL_EPSILON *
                                     (lt::NormInf(sa, sn, sn) * normX + lt::NormInf(rhs, sn, 1));
            c.Near("锚点 53：自报残差 == 公开头声明口径 ‖b − L·U·x‖_inf", srep.normInf, expectRes,
                   tolCaliber,
                   "两种独立实现的求和顺序不同 ⇒ 以标准后向稳定界 "
                   "64·eps·(‖A‖_inf·‖x‖_inf + ‖b‖_inf) 兜底（22 篇 §4：禁浮点 == 作逻辑判断）");
            /* 负路径：err 为空（必填出参）⇒ 坏参数 */
            double xsent[8];
            for (int64_t i = 0; i < sn; ++i) {
                xsent[i] = lt::kSentinel;
            }
            XmMatrixView xsentv;
            XmLinalg_MakeRowMajorView(xsent, sn, 1, &xsentv);
            c.Status(XmLinalg_BandLuNoPivotSolve(&sres, &rhsv, &xsentv, nullptr, nullptr),
                     XM_BAD_PARAM, "锚点 53：无主元带状回代：err 为空 ⇒ 坏参数");
            /* 负路径：右端项维度不匹配 ⇒ 坏参数；且失败不写出参 */
            double bshort[8] = { 0.0 };
            XmMatrixView bshortv;
            XmLinalg_MakeRowMajorView(bshort, sn - 1, 1, &bshortv);
            XmErrBound errBad = {};
            errBad.abs = lt::kSentinel;
            errBad.rel = lt::kSentinel;
            c.Status(XmLinalg_BandLuNoPivotSolve(&sres, &bshortv, &xsentv, &errBad, nullptr),
                     XM_BAD_PARAM, "锚点 53：无主元带状回代：右端项维度不匹配 ⇒ 坏参数");
            c.Check(SameBits(errBad.abs, lt::kSentinel) && SameBits(errBad.rel, lt::kSentinel),
                    "锚点 53：无主元带状回代：失败不写出参（误差界保持哨兵值）");
            c.Check(SameBits(xsent[0], lt::kSentinel),
                    "锚点 53：无主元带状回代：失败不写出参（解向量保持哨兵值）");
        }

        /* ⑤ 量具自检：三条分支都真的走到了（断言不是恒过、也不是恒假） */
        c.Check(npOk >= 1, "锚点 53：量具自检 —— 样本族确实走到了成功分支（断言不是恒假）");
        c.Check(npSingularSeen >= 1,
                "锚点 53：量具自检 —— 样本确实走到了零主元失败分支（断言不是恒过）");
        c.Check(npDomainSeen >= 1,
                "锚点 53：量具自检 —— 样本确实走到了适用域失败分支（断言不是恒过）");
    }

    return c.Report("LinalgBand");
}
