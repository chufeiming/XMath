/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TriSolve.cpp
 *  模块:   linalg（L3 稠密线性代数） / trisolve（三角求解与带状 LU）
 *  职责:   三角求解（含置换与结构校验）、带状 LU 分解与带状回代
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 带存储采用"带号"布局**：存储为 n 行（索引 = 矩阵的**列** j）× W 列
 *      （索引 = 带号 r = (2·kl+ku)+i−j），W = 4·kl+ku+1。矩阵元素 A(i,j) 存于
 *      `band[j][(2·kl+ku)+i−j]` ⇒ 可表示的下标差范围 `-(2·kl+ku) <= i-j <= 2·kl`
 *      （即**下带 2·kl、上带 2·kl+ku**）。为什么不是"每行一个带号"：**行交换会把
 *      乘子一起搬走**，而乘子的带号随行号变化 ⇒ 只有"带号 = 行−列"的布局才能让
 *      行交换退化成"逐列换两个带号槽位"，且乘子与 U 元素随行整体移动（这才使
 *      `P·A = L·U` 成立）。
 *      ★ **订正（2026-10-25，W-N7a）**：本段原文写的是 `r = kl+ku+i−j`、
 *      `W = 2·kl+ku+2` ⇒ **与实现不符**（实现的带号基准恒为 `2·kl+ku`、行宽恒为
 *      `4·kl+ku+1`）⇒ 本波按实现订正（**只改注释**，逻辑一字未动；公共头同步见
 *      `include/XMath/Linalg/TriSolve.h` rev4）。
 *
 *      **R2 主元只在带内搜索**：带内无非零主元 ⇒ `XM_SINGULAR`，**不**越出带外
 *      找主元（07 篇 §4.11：越带即破坏 O(n·b) 的复杂度承诺）。代价与规模：
 *      选主元 O(n·kl)、消元 O(n·kl·(kl+ku))、存储 O(n·(4kl+ku+1))。
 *
 *      **R3 三角求解必须先验结构**：输入不是三角阵 ⇒ `XM_BAD_PARAM`，不静默按
 *      三角处理（07 篇 §6 锚点 11）。判据用有界容差（100·eps·max|A|），不用
 *      浮点 `==`（22 篇 §4）。
 *
 *      **R4 残差与误差界分开**：解的前向误差界需要 cond 的**上界**（本层不提供）
 *      ⇒ `err.abs` 恒为 +inf；残差另用 `XmLinalgResidual` 承载（28 篇 D-14）。
 *
 *      **R5 带状回代不带选项**：带状回代的代价由**带宽**决定（O(n·(kl+ku)²)），
 *      与分块大小无关 ⇒ 选项形参永远不会被消费（死配置指针形参）⇒ 公共面上
 *      删掉该形参（骨架期，公共面越小越好）。
 *
 *      **R6 无主元路径的带存储窗口更窄，且失败语义按成因分类**（28 篇 D-110 丙案）：
 *      无主元消元**不换行** ⇒ 乘子只落在下带 `kl`、U 的填充只到超对角线 `kl+ku`
 *      ⇒ 带存储行宽 `2·kl+ku+1`（带内主元路径是 `4·kl+ku+1`）⇒ **两条路径的
 *      结果缓冲不可互换** ⇒ 各自一套结构体与一套查询入口。失败按成因分类：**主元
 *      恰为 0** ⇒ `XM_SINGULAR`（07 篇 §5「LU 检出精确零主元」）；**输入不在声明
 *      的带内** ⇒ `XM_DOMAIN`（适用域被违反）⇒ **不用一个码混说两件事**。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/trisolve、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_TriSolve、XmLinalg_BandLuQuery、XmLinalg_BandLuFactor、
 *          XmLinalg_BandLuSolve、XmLinalg_BandLuNoPivotQuery、
 *          XmLinalg_BandLuFactorNoPivot、XmLinalg_BandLuNoPivotSolve
 *  不变量: 带内主元路径：行宽恒为 4·kl+ku+1、A(i,j) 恒存于
 *          band[j][(2·kl+ku)+i−j]；无主元路径：行宽恒为 2·kl+ku+1、A(i,j) 恒存于
 *          band[j][(kl+ku)+i−j]
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev7  **补齐三条求解入口的 `XM_NUMERIC` 数值失效守卫**
 *                      （W-R12-RVF-L3）：`XmLinalg_TriSolve` /
 *                      `XmLinalg_BandLuSolve` / `XmLinalg_BandLuNoPivotSolve` 的
 *                      公共头**早已声明**「运算中产生 NaN / ±Inf ⇒ `XM_NUMERIC`」，
 *                      但实现侧此前**无守卫** ⇒ 07 篇 §6 锚点 22（层内契约）在
 *                      这三条入口上**未被兑现**（W-R12-RVF-L3 的 retvallist 正向
 *                      判读发现：公共头声明了实现产生不出的码）⇒ 补守卫。
 *                      ★ 守卫置于**提交之前** ⇒ 失败路径上 x / err / residual
 *                      全部保持调用方原值（22 篇 §3.1 通则：失败不写出参）；残差
 *                      改为先算局部量、提交阶段再写调用方出参 ⇒ 保持同一失败契约。
 *                      ★ **签名与结构体布局一字未改** ⇒ ABI 零漂移（23 篇 §5）。
 *      2026-10-25  rev6  **新增「无主元」带状分解路径**（28 篇 D-110 丙案；07 篇 §8
 *                      ADR-13 草案）：新增 `XmLinalg_BandLuNoPivotQuery` /
 *                      `XmLinalg_BandLuFactorNoPivot` / `XmLinalg_BandLuNoPivotSolve`
 *                      与层内私有带存储助手（`NoPivotUpperReach` / `NoPivotLowerReach`
 *                      / `NoPivotWidth` / `NoPivotGet` / `NoPivotSet` /
 *                      `ClampBandHalfWidth`）。★ **为什么另立路径而不是改现有入口**：
 *                      带内主元路径是 `[STABLE]` 且诚实失败路径**不能删**（D-103）；
 *                      而无主元路径的**带存储窗口**（`2·kl+ku+1` vs `4·kl+ku+1`）、
 *                      **失败语义**（零主元 ⇒ `XM_SINGULAR`；带外元素 ⇒
 *                      `XM_DOMAIN`）与**误差界形式**（逐元素 `γ_n·‖|L||U|‖_F`，
 *                      不用带内主元那套 `γ_n·‖L‖_F·‖U‖_F`）**全不相同** ⇒ 合进
 *                      同一个入口等于让一个符号背两套契约。
 *                      ★ **带内主元路径的实现逻辑一字未动** ⇒ 既有行为零漂移。
 *      2026-10-25  rev5  **带宽度契约化**（07 篇 §8 / ADR-13 草案；28 篇 D-106）：
 *                      盒式头 R1 / R2 与「不变量」段里**与实现不符**的带存储布局
 *                      描述**按实现订正**（带号基准 `kl+ku` ⇒ `2·kl+ku`；行宽
 *                      `2·kl+ku+2` ⇒ `4·kl+ku+1`；存储量 `O(n·(2kl+ku+2))` ⇒
 *                      `O(n·(4kl+ku+1))`）—— 这三处是**自初版起就与实现不一致**的
 *                      陈旧描述（实现侧 `BandUpperReach` / `BandLowerReach` /
 *                      `BandWidth` 一直是 `2·kl+ku` / `2·kl` / `4·kl+ku+1`）
 *                      ⇒ ★ **只改注释**：带存储的寻址公式、行宽、判定逻辑
 *                      **一字未动** ⇒ **行为零漂移**。
 *      2026-10-25  rev3  带状 LU 的三处修复（28 篇 D-100 rev1）+ 越窗显式失败（D-103）：
 *                      ① 前代窗口 `k+kl` ⇒ `k+2·kl`（换行后乘子实际可达 2·kl ⇒ 原实现
 *                         漏项 ⇒ **解错**，实测 ‖A·x−b‖ 相对 7.3%–37%）；
 *                      ② 回代窗口 `k+kl+ku` ⇒ `k+2·kl+ku`（防御性：U 的填充元素可达
 *                         `2·kl+ku`）；
 *                      ③ 残差块改为**公开头声明口径** `b − P⁻¹·L·U·x`（`z=U·x` 窗
 *                         `2·kl+ku` ⇒ `y=L·z` **就地、k 递减**、窗 `2·kl` ⇒ 逆置换）；
 *                      ④ 换行前**检测**「是否会丢弃非零元素」⇒ 会则返回
 *                         `XM_UNSUPPORTED`（D-103：不许沉默给错值 ⇒ 不产出错的分解）。
 *                      ★ **签名与结构体布局一字未改** ⇒ ABI 零漂移。
 *      2026-10-21  rev2  XmLinalg_BandLuSolve 去掉未被消费的配置指针形参
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/TriSolve.h"

#include "Internal/XmI_Linalg.h"

#include <cmath>
#include <limits>

namespace {

using xm::linalg::IsZero;
using xm::linalg::Workspace;

/// 带存储的上带可达距离（矩阵下标差 i−j 的最小值）
/// @note **为什么比 ku 大**：带内换行会把 U 的填充元素搬到更高的行 ⇒ 填充元素
///       的下标差最远可达 (kl+ku−1)+kl ⇒ 上带窗口必须留出这段余量，否则换行
///       会把有效元素丢到窗口之外（分解随即不成立）。
int64_t BandUpperReach(int64_t kl, int64_t ku)
{
    return (2 * kl) + ku;
}

/// 带存储的下带可达距离（矩阵下标差 i−j 的最大值）
/// @note 同上：换行会把乘子往下搬 ⇒ 下带窗口要留出 2·kl 的余量。
int64_t BandLowerReach(int64_t kl, int64_t ku)
{
    (void)ku;
    return 2 * kl;
}

/// 带存储的行宽（带号槽位数）
int64_t BandWidth(int64_t kl, int64_t ku)
{
    return BandUpperReach(kl, ku) + BandLowerReach(kl, ku) + 1;
}

/// 带存储取值：A(i,j)；越界（不在带内）返回 0
double BandGet(const double* band, int64_t n, int64_t kl, int64_t ku, int64_t i, int64_t j)
{
    if ((i < 0) || (i >= n) || (j < 0) || (j >= n)) {
        return 0.0;
    }
    const int64_t r = BandUpperReach(kl, ku) + i - j;
    if ((r < 0) || (r >= BandWidth(kl, ku))) {
        return 0.0;
    }
    return band[(j * BandWidth(kl, ku)) + r];
}

/// 带存储写值：A(i,j)；越界时丢弃（调用方保证写入落在带内）
void BandSet(double* band, int64_t n, int64_t kl, int64_t ku, int64_t i, int64_t j, double v)
{
    if ((i < 0) || (i >= n) || (j < 0) || (j >= n)) {
        return;
    }
    const int64_t r = BandUpperReach(kl, ku) + i - j;
    if ((r < 0) || (r >= BandWidth(kl, ku))) {
        return;
    }
    band[(j * BandWidth(kl, ku)) + r] = v;
}

/// 带状行交换：交换矩阵行 r1 与 r2（乘子与 U 元素随行整体移动）
/// @note **带号随行号变化**：元素 (i,j) 的带号是 `上带可达 + i−j` ⇒ 行 r1 的
///       元素换到行 r2 后带号要跟着变（同列内换槽位，不是原地对调）。
///       两端槽位都存在时对调；只有一端存在时，另一端的元素被丢弃（该元素已经
///       落在扩展带窗口之外，属于超出本实现覆盖范围的情形）。
void BandSwapRows(double* band, int64_t n, int64_t kl, int64_t ku, int64_t r1, int64_t r2)
{
    const int64_t w = BandWidth(kl, ku);
    for (int64_t j = 0; j < n; ++j) {
        const int64_t s1 = BandUpperReach(kl, ku) + r1 - j;
        const int64_t s2 = BandUpperReach(kl, ku) + r2 - j;
        const bool ok1 = (s1 >= 0) && (s1 < w);
        const bool ok2 = (s2 >= 0) && (s2 < w);
        if (ok1 && ok2) {
            const double t = band[(j * w) + s1];
            band[(j * w) + s1] = band[(j * w) + s2];
            band[(j * w) + s2] = t;
        } else if (ok1) {
            band[(j * w) + s1] = 0.0;
        } else if (ok2) {
            band[(j * w) + s2] = 0.0;
        }
    }
}

/// 带状行交换是否会**丢弃非零元素**（D-103 的分解失真检测）
/// @note **为什么要检测**：带存储的下带窗口是 2·kl（文件头 R1）；**连锁换行**时
///       乘子会被再往下搬一次 ⇒ 越过窗口 ⇒ `BandSwapRows` 的两个丢弃分支
///       （`:132` / `:134`）把该元素抹成 0 ⇒ `P·A ≠ L·U` ⇒ **分解本身失真**。
/// @note **判据**：两端槽位只有一端在窗口内时，另一端的元素无处可去 ⇒ 被丢弃；
///       被丢弃的元素**恰为 0** 时不丢信息（⇒ 不判失败）。
/// @note **为什么不用浮点 `==`**：用 `IsZero`（有界判零；NaN 判为非零；22 篇 §4）。
/// @note **不做"非零"以外的容差放宽**：宁可对极小的非零元素也显式失败 ⇒
///       **不许沉默给错值**（28 篇 D-103）。
bool BandSwapWouldDrop(const double* band, int64_t n, int64_t kl, int64_t ku, int64_t r1, int64_t r2)
{
    const int64_t w = BandWidth(kl, ku);
    for (int64_t j = 0; j < n; ++j) {
        const int64_t s1 = BandUpperReach(kl, ku) + r1 - j;
        const int64_t s2 = BandUpperReach(kl, ku) + r2 - j;
        const bool ok1 = (s1 >= 0) && (s1 < w);
        const bool ok2 = (s2 >= 0) && (s2 < w);
        if (ok1 == ok2) {
            /* 两端都在窗口内 ⇒ 换槽位不丢元素；两端都在窗口外 ⇒ 本来就没有元素 */
            continue;
        }
        const int64_t s = ok1 ? s1 : s2; /* 与 BandSwapRows 的丢弃分支同槽位 */
        if (!IsZero(band[(j * w) + s])) {
            return true;
        }
    }
    return false;
}

/* ── 无主元带存储（R6）───────────────────────────────────────────────────────
 * 布局与带内主元路径**不同**：带号基准 = (kl+ku)、行宽 = 2·kl+ku+1。
 *   · L 的乘子：i−j ∈ [1, kl]（下带 kl）
 *   · U：j−i ∈ [0, kl+ku]（超对角线 kl+ku —— 无主元消元第 k 步要更新到第
 *     k+kl+ku 列 ⇒ 填充元素最远落在超对角线 kl+ku）
 * ⇒ 两条路径的结果缓冲**不可互换** ⇒ 各自一套结构体与查询入口。
 * -------------------------------------------------------------------------- */

/// 无主元带存储的上带可达距离（U 的填充元素最远可达的超对角线）
int64_t NoPivotUpperReach(int64_t kl, int64_t ku)
{
    return kl + ku;
}

/// 无主元带存储的下带可达距离（L 的乘子最远可达）
int64_t NoPivotLowerReach(int64_t kl, int64_t ku)
{
    (void)ku;
    return kl;
}

/// 无主元带存储的行宽（带号槽位数）= kl + (kl+ku) + 1 = 2·kl+ku+1
int64_t NoPivotWidth(int64_t kl, int64_t ku)
{
    return NoPivotUpperReach(kl, ku) + NoPivotLowerReach(kl, ku) + 1;
}

/// 无主元带存储取值：A(i,j)；越界（不在带内）返回 0
double NoPivotGet(const double* band, int64_t n, int64_t kl, int64_t ku, int64_t i, int64_t j)
{
    if ((i < 0) || (i >= n) || (j < 0) || (j >= n)) {
        return 0.0;
    }
    const int64_t r = NoPivotUpperReach(kl, ku) + i - j;
    if ((r < 0) || (r >= NoPivotWidth(kl, ku))) {
        return 0.0;
    }
    return band[(j * NoPivotWidth(kl, ku)) + r];
}

/// 无主元带存储写值：A(i,j)；越界时丢弃（调用方保证写入落在带内）
void NoPivotSet(double* band, int64_t n, int64_t kl, int64_t ku, int64_t i, int64_t j, double v)
{
    if ((i < 0) || (i >= n) || (j < 0) || (j >= n)) {
        return;
    }
    const int64_t r = NoPivotUpperReach(kl, ku) + i - j;
    if ((r < 0) || (r >= NoPivotWidth(kl, ku))) {
        return;
    }
    band[(j * NoPivotWidth(kl, ku)) + r] = v;
}

/// 带半宽的**生效值**：超过 n−1 的部分没有意义（矩阵最多跨 n−1 条带号）
/// @note **为什么要夹**：带半宽由调用方给出，若不夹，`2·kl+ku+1` 的行宽算式在
///       极大 kl 下会溢出，且会让调用方按天文数字的容量分配缓冲。
int64_t ClampBandHalfWidth(int64_t half, int64_t n)
{
    return (half > (n - 1)) ? (n - 1) : half;
}

} /* namespace */

XmStatus XmLinalg_TriSolve(const XmMatrixView* a, const XmLinalgOpts* opts, int32_t upper,
                            int32_t unitDiagonal, const int64_t* ipiv, int64_t ipivCount,
                            const XmMatrixView* b, XmMatrixView* x, XmErrBound* err,
                            XmLinalgResidual* residual)
{
    if ((a == nullptr) || (b == nullptr) || (x == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckSquare(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t n = a->rows;
    const XmStatus bst = xm::linalg::PrecheckMatrix(b, opts, XM_LINALG_MAX_DIM_F64);
    if (bst != XM_OK) {
        return bst;
    }
    if ((b->rows != n) || (x->rows != n) || (b->cols != x->cols)) {
        return XM_BAD_PARAM;
    }
    if (x->data == nullptr) {
        return XM_BAD_PARAM;
    }
    const int64_t nr = b->cols;
    if ((ipiv != nullptr) && (ipivCount < 0)) {
        return XM_BAD_PARAM;
    }

    /* 结构校验：必须是三角阵（容差 100·eps·max|A|） */
    double maxAbs = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            const double v = a->data[(i * a->rowStride) + (j * a->colStride)];
            const double av = (v < 0.0) ? -v : v;
            if (av > maxAbs) {
                maxAbs = av;
            }
        }
    }
    const double structTol = 100.0 * XM_REAL_EPSILON * maxAbs;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            if ((upper != 0) ? (i > j) : (i < j)) {
                const double v = a->data[(i * a->rowStride) + (j * a->colStride)];
                const double av = (v < 0.0) ? -v : v;
                if (av > structTol) {
                    return XM_BAD_PARAM; /* 不是三角阵：不静默按三角处理 */
                }
            }
        }
    }

    Workspace ws;
    const XmStatus wsSt = ws.Init(nullptr, (n * nr) + n);
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* work = ws.Alloc(n * nr);
    double* prod = ws.Alloc(n);
    if ((work == nullptr) || (prod == nullptr)) {
        return XM_OOM;
    }

    /* 复制右端项并施加行置换 */
    for (int64_t j = 0; j < nr; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            work[(i * nr) + j] = b->data[(i * b->rowStride) + (j * b->colStride)];
        }
    }
    if (ipiv != nullptr) {
        for (int64_t s = 0; s < ipivCount; ++s) {
            const int64_t p = ipiv[s];
            if ((p < 0) || (p >= n)) {
                return XM_BAD_PARAM;
            }
            if (p != s) {
                for (int64_t j = 0; j < nr; ++j) {
                    const double t = work[(s * nr) + j];
                    work[(s * nr) + j] = work[(p * nr) + j];
                    work[(p * nr) + j] = t;
                }
            }
        }
    }

    /* 前代 / 回代 */
    for (int64_t j = 0; j < nr; ++j) {
        if (upper == 0) {
            for (int64_t i = 0; i < n; ++i) {
                double sum = work[(i * nr) + j];
                for (int64_t k = 0; k < i; ++k) {
                    sum -= a->data[(i * a->rowStride) + (k * a->colStride)] *
                           work[(k * nr) + j];
                }
                if (unitDiagonal == 0) {
                    const double d = a->data[(i * a->rowStride) + (i * a->colStride)];
                    if (IsZero(d)) {
                        return XM_SINGULAR;
                    }
                    sum /= d;
                }
                work[(i * nr) + j] = sum;
            }
        } else {
            for (int64_t ii = 0; ii < n; ++ii) {
                const int64_t i = n - 1 - ii;
                double sum = work[(i * nr) + j];
                for (int64_t k = i + 1; k < n; ++k) {
                    sum -= a->data[(i * a->rowStride) + (k * a->colStride)] *
                           work[(k * nr) + j];
                }
                if (unitDiagonal == 0) {
                    const double d = a->data[(i * a->rowStride) + (i * a->colStride)];
                    if (IsZero(d)) {
                        return XM_SINGULAR;
                    }
                    sum /= d;
                }
                work[(i * nr) + j] = sum;
            }
        }
    }

    /* 残差：b − A·x（原始 b 与原始 A） */
    double resInf = 0.0;
    double resFrob = 0.0;
    if (residual != nullptr) {
        double maxRes = 0.0;
        double sumSq = 0.0;
        for (int64_t j = 0; j < nr; ++j) {
            for (int64_t i = 0; i < n; ++i) {
                double s = 0.0;
                for (int64_t k = 0; k < n; ++k) {
                    s += a->data[(i * a->rowStride) + (k * a->colStride)] * work[(k * nr) + j];
                }
                prod[i] = s;
            }
            for (int64_t i = 0; i < n; ++i) {
                const double r =
                    b->data[(i * b->rowStride) + (j * b->colStride)] - prod[i];
                const double ar = (r < 0.0) ? -r : r;
                if (ar > maxRes) {
                    maxRes = ar;
                }
                sumSq += r * r;
            }
        }
        resInf = maxRes;
        resFrob = std::sqrt(sumSq);
    }

    /* ★ 数值失效守卫（07 篇 §6 锚点 22；03 篇 §5.1）：运算中产生 NaN / ±Inf ⇒
     *   `XM_NUMERIC`。**为什么与 `XM_BAD_PARAM` 可区分**：入参含 NaN 由
     *   `PrecheckMatrix` 拦截（→ `XM_BAD_PARAM`）；这里拦的是**运算中**才产生的
     *   非有限值（入参含 ±Inf 会被放行 ⇒ 03 篇 §5.1 的溢出口径）。
     *   守卫置于**提交之前** ⇒ 失败路径上 x / err / residual 全部保持调用方原值
     *   （22 篇 §3.1 通则：失败不写出参）。 */
    if (!xm::linalg::AllFinite(work, n * nr) || !Xm_IsFinite(resInf) || !Xm_IsFinite(resFrob)) {
        return XM_NUMERIC;
    }

    /* ── 提交 ── */
    for (int64_t j = 0; j < nr; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            x->data[(i * x->rowStride) + (j * x->colStride)] = work[(i * nr) + j];
        }
    }
    if (residual != nullptr) {
        residual->normInf = resInf;
        residual->normFrob = resFrob;
    }
    /* 前向误差界不可得（需要 cond 的上界，本层不提供）⇒ 诚实的 +inf */
    xm::linalg::FillUnknownBound(err);
    return XM_OK;
}

XmStatus XmLinalg_BandLuQuery(const XmMatrixView* a, int64_t kl, int64_t ku,
                              const XmLinalgOpts* opts, XmLinalgQuery* q)
{
    if (q == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((kl < 0) || (ku < 0)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckSquare(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t n = a->rows;
    XmLinalg_QueryInit(q);
    /* 工作区：带存储（n×W）+ 主元数组（n） */
    q->workspaceWords = (n * BandWidth(kl, ku)) + n;
    q->factorRows = n;
    q->factorCols = BandWidth(kl, ku);
    q->permLength = n;
    q->secondRows = 0;
    q->secondCols = 0;
    q->scalarCount = 0;
    return XM_OK;
}

XmStatus XmLinalg_BandLuFactor(const XmMatrixView* a, int64_t kl, int64_t ku,
                                const XmLinalgOpts* opts, void* work, XmLinalgBandLuResult* result)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((kl < 0) || (ku < 0)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckSquare(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t n = a->rows;
    const int64_t w = BandWidth(kl, ku);
    if ((result->lu.data == nullptr) || (result->pivot == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((result->lu.rows < n) || (result->lu.cols < w)) {
        result->lu.rows = n;
        result->lu.cols = w;
        return XM_OVERFLOW;
    }

    Workspace ws;
    const XmStatus wsSt = ws.Init(work, (n * w) + n);
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* band = ws.Alloc(n * w);
    int64_t* pivot = ws.AllocInts(n);
    if ((band == nullptr) || (pivot == nullptr)) {
        return XM_OOM;
    }

    /* 装载带存储（带外的输入元素按带状矩阵定义被忽略） */
    for (int64_t i = 0; i < n * w; ++i) {
        band[i] = 0.0; /* **必须先清零**：U 的填充区与扩展带区在工作区里是未初始化内存 */
    }
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            const double v = a->data[(i * a->rowStride) + (j * a->colStride)];
            if (((i - j) >= -ku) && ((i - j) <= kl)) {
                BandSet(band, n, kl, ku, i, j, v);
            }
        }
    }

    /* 带内部分主元分解 */
    for (int64_t k = 0; k < n; ++k) {
        const int64_t km = (k + kl < n - 1) ? (k + kl) : (n - 1);
        int64_t p = k;
        double best = std::fabs(BandGet(band, n, kl, ku, k, k));
        for (int64_t i = k + 1; i <= km; ++i) {
            const double v = std::fabs(BandGet(band, n, kl, ku, i, k));
            if (v > best) {
                best = v;
                p = i;
            }
        }
        pivot[k] = p;
        if (IsZero(best)) {
            return XM_SINGULAR; /* 带内无非零主元：绝不越出带外寻找 */
        }
        if (p != k) {
            /* ★ D-103：换行前**检测**乘子是否会越过扩展带窗口（下带 2·kl）。
             *   越窗元素在 `BandSwapRows` 里被直接丢弃 ⇒ `P·A ≠ L·U` ⇒ **分解失真**
             *   （W-N5a 实测 33/40 样本失真）。裁定「不许沉默给错值」⇒ 会丢非零
             *   元素时**显式失败**（`XM_UNSUPPORTED`）⇒ **不产出一个错的分解**
             *   （失败的出参保持调用方原值，见 core/status 盒式头 R2）。 */
            if (BandSwapWouldDrop(band, n, kl, ku, k, p)) {
                return XM_UNSUPPORTED;
            }
            BandSwapRows(band, n, kl, ku, k, p);
        }
        const double akk = BandGet(band, n, kl, ku, k, k);
        /* 消元：更新范围受带存储宽度限制（U 的超对角线最多 kl+ku） */
        const int64_t jmax = (k + kl + ku < n - 1) ? (k + kl + ku) : (n - 1);
        for (int64_t i = k + 1; i <= km; ++i) {
            const double lik = BandGet(band, n, kl, ku, i, k);
            const double l = lik / akk;
            BandSet(band, n, kl, ku, i, k, l);
            for (int64_t j = k + 1; j <= jmax; ++j) {
                const double ukj = BandGet(band, n, kl, ku, k, j);
                BandSet(band, n, kl, ku, i, j, BandGet(band, n, kl, ku, i, j) - (l * ukj));
            }
        }
    }

    /* 后向误差界：γ_n·‖L‖_F·‖U‖_F（用带内元素估计，规模随带宽而非 n） */
    double lSq = 0.0;
    double uSq = 0.0;
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t r = 0; r < w; ++r) {
            const double v = band[(j * w) + r];
            if (r <= kl + ku) {
                uSq += v * v;
            } else {
                lSq += v * v;
            }
        }
    }
    lSq += static_cast<double>(n); /* L 的单位对角 */
    const double bound =
        xm::linalg::BackwardBound(static_cast<int64_t>(n), std::sqrt(lSq) * std::sqrt(uSq));
    if (!xm::linalg::AllFinite(band, n * w) || !Xm_IsFinite(bound)) {
        return XM_NUMERIC;
    }

    /* ── 提交 ── */
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t r = 0; r < w; ++r) {
            result->lu.data[(j * result->lu.rowStride) + (r * result->lu.colStride)] =
                band[(j * w) + r];
        }
    }
    for (int64_t k = 0; k < n; ++k) {
        result->pivot[k] = pivot[k];
    }
    result->kl = kl;
    result->ku = ku;
    result->pivotCount = n;
    result->err.abs = bound;
    result->err.rel = 0.0;
    result->cert = XM_CERT_BOUNDED;
    return XM_OK;
}

XmStatus XmLinalg_BandLuSolve(const XmLinalgBandLuResult* lu,
                               const XmMatrixView* b, XmMatrixView* x, XmErrBound* err,
                               XmLinalgResidual* residual)
{
    if ((lu == nullptr) || (b == nullptr) || (x == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 带状回代不使用分块参数（复杂度由带宽决定，与 blockSize 无关）⇒ 公共面上
     * 不接收选项形参（骨架期，公共面越小越好） */
    if ((lu->kl < 0) || (lu->ku < 0)) {
        return XM_BAD_PARAM;
    }
    const int64_t n = lu->lu.rows;
    const int64_t w = BandWidth(lu->kl, lu->ku);
    if (lu->lu.cols < w) {
        return XM_BAD_PARAM;
    }
    /* 扩展带窗口的可达距离（带存储的布局口径，见 TriSolve.h 的布局说明）：
     *   下带 `2·kl`（L 的乘子可达）、上带 `2·kl+ku`（U 的填充元素可达）。
     *   **为什么不是 kl / kl+ku**：带内换行会把乘子往下搬、把 U 的填充往上搬
     *   ⇒ 乘子实际可达 `2·kl` ⇒ 前代 / 回代 / 残差都必须按**扩展窗口**取
     *   （否则换行后前代漏项 ⇒ 解错，28 篇 D-100 rev1）。
     *   先夹到 n−1 ⇒ `2·kl` 与 `2·kl+ku` 不溢出（kl / ku 由调用方给定）。 */
    const int64_t lowerReach = (lu->kl > (n - 1)) ? (n - 1) : (2 * lu->kl);
    const int64_t upperReach = (lu->ku > (n - 1)) ? (n - 1) : (lowerReach + lu->ku);
    if ((b->rows != n) || (x->rows != n) || (b->cols != x->cols)) {
        return XM_BAD_PARAM;
    }
    if ((x->data == nullptr) || (lu->lu.data == nullptr)) {
        return XM_BAD_PARAM;
    }
    const int64_t nr = b->cols;

    /* 取带存储到工作区（求解期间不改调用方的缓冲） */
    Workspace ws;
    const XmStatus wsSt = ws.Init(nullptr, (n * w) + n + n);
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* band = ws.Alloc(n * w);
    double* work = ws.Alloc(n * nr);
    double* prod = ws.Alloc(n);
    if ((band == nullptr) || (work == nullptr) || (prod == nullptr)) {
        return XM_OOM;
    }
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t r = 0; r < w; ++r) {
            band[(j * w) + r] = lu->lu.data[(j * lu->lu.rowStride) + (r * lu->lu.colStride)];
        }
    }

    /* 右端项 + 行置换 */
    for (int64_t j = 0; j < nr; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            work[(i * nr) + j] = b->data[(i * b->rowStride) + (j * b->colStride)];
        }
    }
    if (lu->pivot != nullptr) {
        for (int64_t k = 0; k < n; ++k) {
            const int64_t p = lu->pivot[k];
            if ((p < 0) || (p >= n)) {
                return XM_BAD_PARAM;
            }
            if (p != k) {
                for (int64_t j = 0; j < nr; ++j) {
                    const double t = work[(k * nr) + j];
                    work[(k * nr) + j] = work[(p * nr) + j];
                    work[(p * nr) + j] = t;
                }
            }
        }
    }

    /* 前代（L：单位下三角；乘子可达 2·kl —— 换行会把乘子往下搬） */
    for (int64_t j = 0; j < nr; ++j) {
        for (int64_t k = 0; k < n; ++k) {
            const int64_t km = (k + lowerReach < n - 1) ? (k + lowerReach) : (n - 1);
            for (int64_t i = k + 1; i <= km; ++i) {
                const double lik = BandGet(band, n, lu->kl, lu->ku, i, k);
                work[(i * nr) + j] -= lik * work[(k * nr) + j];
            }
        }
    }
    /* 回代（U：上三角；超对角线最多 2·kl+ku —— 换行会把 U 的填充往上搬） */
    for (int64_t j = 0; j < nr; ++j) {
        for (int64_t ii = 0; ii < n; ++ii) {
            const int64_t k = n - 1 - ii;
            double sum = work[(k * nr) + j];
            const int64_t jmax = (k + upperReach < n - 1) ? (k + upperReach) : (n - 1);
            for (int64_t c = k + 1; c <= jmax; ++c) {
                sum -= BandGet(band, n, lu->kl, lu->ku, k, c) * work[(c * nr) + j];
            }
            const double d = BandGet(band, n, lu->kl, lu->ku, k, k);
            if (IsZero(d)) {
                return XM_SINGULAR;
            }
            work[(k * nr) + j] = sum / d;
        }
    }

    /* 残差：b − P⁻¹·L·U·x（公开头声明口径；原 A 已被分解覆盖 ⇒ 用因子形式） */
    double resInf = 0.0;
    double resFrob = 0.0;
    if (residual != nullptr) {
        double maxRes = 0.0;
        double sumSq = 0.0;
        for (int64_t j = 0; j < nr; ++j) {
            /* z = U·x（上带窗口 2·kl+ku：换行会把 U 的填充元素往上搬） */
            for (int64_t k = 0; k < n; ++k) {
                double s = 0.0;
                const int64_t jmax = (k + upperReach < n - 1) ? (k + upperReach) : (n - 1);
                for (int64_t c = k; c <= jmax; ++c) {
                    s += BandGet(band, n, lu->kl, lu->ku, k, c) * work[(c * nr) + j];
                }
                prod[k] = s;
            }
            /* y = L·z（**就地、k 递减**；下带窗口 2·kl：乘子可达 2·kl）
             *   ★ **k 必须递减**：k 递增时读到的 prod[k] 已被前面步骤累加过
             *   ⇒ 算成 L·(L·z)（W-N4d 的 0.171 即此故）⇒ **禁止**改成 `+=` 的
             *   朴素递增式（28 篇 D-100 rev1 ②）。 */
            for (int64_t k = n - 1; k >= 0; --k) {
                const double zk = prod[k];
                const int64_t km = (k + lowerReach < n - 1) ? (k + lowerReach) : (n - 1);
                for (int64_t i = k + 1; i <= km; ++i) {
                    prod[i] += BandGet(band, n, lu->kl, lu->ku, i, k) * zk;
                }
            }
            /* 逆置换：把行交换序列逆序施加 */
            if (lu->pivot != nullptr) {
                for (int64_t k = n - 1; k >= 0; --k) {
                    const int64_t p = lu->pivot[k];
                    if (p != k) {
                        const double t = prod[k];
                        prod[k] = prod[p];
                        prod[p] = t;
                    }
                }
            }
            for (int64_t i = 0; i < n; ++i) {
                const double r = b->data[(i * b->rowStride) + (j * b->colStride)] - prod[i];
                const double ar = (r < 0.0) ? -r : r;
                if (ar > maxRes) {
                    maxRes = ar;
                }
                sumSq += r * r;
            }
        }
        resInf = maxRes;
        resFrob = std::sqrt(sumSq);
    }

    /* ★ 数值失效守卫（07 篇 §6 锚点 22；03 篇 §5.1）：运算中产生 NaN / ±Inf ⇒
     *   `XM_NUMERIC`。**为什么与 `XM_BAD_PARAM` 可区分**：入参含 NaN 由
     *   `PrecheckMatrix` 拦截（→ `XM_BAD_PARAM`）；这里拦的是**运算中**才产生的
     *   非有限值（入参含 ±Inf 会被放行 ⇒ 03 篇 §5.1 的溢出口径）。
     *   守卫置于**提交之前** ⇒ 失败路径上 x / err / residual 全部保持调用方原值
     *   （22 篇 §3.1 通则：失败不写出参）。 */
    if (!xm::linalg::AllFinite(work, n * nr) || !Xm_IsFinite(resInf) || !Xm_IsFinite(resFrob)) {
        return XM_NUMERIC;
    }

    /* ── 提交 ── */
    for (int64_t j = 0; j < nr; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            x->data[(i * x->rowStride) + (j * x->colStride)] = work[(i * nr) + j];
        }
    }
    if (residual != nullptr) {
        residual->normInf = resInf;
        residual->normFrob = resFrob;
    }
    xm::linalg::FillUnknownBound(err);
    return XM_OK;
}

XmStatus XmLinalg_BandLuNoPivotQuery(const XmMatrixView* a, int64_t kl, int64_t ku,
                                      const XmLinalgOpts* opts, XmLinalgQuery* q)
{
    if (q == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((kl < 0) || (ku < 0)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckSquare(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t n = a->rows;
    const int64_t klc = ClampBandHalfWidth(kl, n);
    const int64_t kuc = ClampBandHalfWidth(ku, n);
    const int64_t w = NoPivotWidth(klc, kuc);
    XmLinalg_QueryInit(q);
    /* 工作区：带存储（n×W）；无主元 ⇒ 无置换数组 ⇒ 不需要额外的 n 个 int64 */
    q->workspaceWords = n * w;
    q->factorRows = n;
    q->factorCols = w;
    q->permLength = 0;
    q->secondRows = 0;
    q->secondCols = 0;
    q->scalarCount = 0;
    return XM_OK;
}

XmStatus XmLinalg_BandLuFactorNoPivot(const XmMatrixView* a, int64_t kl, int64_t ku,
                                       const XmLinalgOpts* opts, void* work,
                                       XmLinalgBandLuNoPivotResult* result)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((kl < 0) || (ku < 0)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = xm::linalg::PrecheckSquare(a, opts, XM_LINALG_MAX_DIM_F64);
    if (st != XM_OK) {
        return st;
    }
    const int64_t n = a->rows;
    const int64_t klc = ClampBandHalfWidth(kl, n);
    const int64_t kuc = ClampBandHalfWidth(ku, n);
    const int64_t w = NoPivotWidth(klc, kuc);
    if (result->lu.data == nullptr) {
        return XM_BAD_PARAM;
    }
    if ((result->lu.rows < n) || (result->lu.cols < w)) {
        /* 例外 E1（22 篇 §3.1）：XM_OVERFLOW 写所需尺寸（调用方据此扩容） */
        result->lu.rows = n;
        result->lu.cols = w;
        return XM_OVERFLOW;
    }

    /* ── 一次扫描求 max|A|（结构容差口径，与三角结构校验同式）── */
    double maxAbs = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            const double v = a->data[(i * a->rowStride) + (j * a->colStride)];
            const double av = (v < 0.0) ? -v : v;
            if (av > maxAbs) {
                maxAbs = av;
            }
        }
    }
    const double structTol = 100.0 * XM_REAL_EPSILON * maxAbs;

    Workspace ws;
    const XmStatus wsSt = ws.Init(work, n * w);
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* band = ws.Alloc(n * w);
    if (band == nullptr) {
        return XM_OOM;
    }
    for (int64_t i = 0; i < n * w; ++i) {
        band[i] = 0.0; /* **必须先清零**：U 的填充区在工作区里是未初始化内存 */
    }

    /* ── 装载带存储 + 适用域检查（带外有不可忽略元素 ⇒ XM_DOMAIN）── */
    double truncSq = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            const double v = a->data[(i * a->rowStride) + (j * a->colStride)];
            const int64_t d = i - j;
            if ((d >= -kuc) && (d <= klc)) {
                NoPivotSet(band, n, klc, kuc, i, j, v);
            } else {
                const double av = (v < 0.0) ? -v : v;
                if (av > structTol) {
                    /* 输入不在声明的带内 ⇒ 本入口的适用域被违反（**不静默截断**） */
                    return XM_DOMAIN;
                }
                truncSq += v * v; /* 容差内的带外元素：计入误差界的截断项 */
            }
        }
    }

    /* ── 无主元消元（高斯消元；主元恒取对角元 ⇒ 置换恒为恒等 P = I）── */
    for (int64_t k = 0; k < n; ++k) {
        const double akk = NoPivotGet(band, n, klc, kuc, k, k);
        if (IsZero(akk)) {
            /* 主元**恰为 0** ⇒ 无主元 LU 不存在（07 篇 §5「LU 检出精确零主元」）。
             * ⚠ 极小但非零的主元**不**按奇异处理（照常分解，误差界如实放大）
             *   ⇒ 不把「数值困难」谎报成「奇异」（03 篇 §5）。 */
            return XM_SINGULAR;
        }
        const int64_t km = (k + klc < n - 1) ? (k + klc) : (n - 1);
        const int64_t jmax = (k + klc + kuc < n - 1) ? (k + klc + kuc) : (n - 1);
        for (int64_t i = k + 1; i <= km; ++i) {
            const double l = NoPivotGet(band, n, klc, kuc, i, k) / akk;
            NoPivotSet(band, n, klc, kuc, i, k, l);
            for (int64_t j = k + 1; j <= jmax; ++j) {
                const double ukj = NoPivotGet(band, n, klc, kuc, k, j);
                NoPivotSet(band, n, klc, kuc, i, j,
                           NoPivotGet(band, n, klc, kuc, i, j) - (l * ukj));
            }
        }
    }

    /* ── 后向误差界（**无主元专有形式**）：γ_n·‖|L||U|‖_F + ‖A − A_band‖_F ──
     *   · `|L||U|` 是逐元素乘积矩阵（无主元消元的标准逐元素后向误差界
     *     `|ΔA| ≤ γ_n·|L||U|`）⇒ 无主元的乘子增长会被**如实**计入界内；
     *   · `‖|L||U|‖_F` 只在带窗口 `-(kl+ku) <= i-j <= kl` 上非零 ⇒ 归算是
     *     O(n·(kl+ku)²)，与消元同阶；
     *   · 截断项覆盖「带外被忽略的元素」（容差内）⇒ 界对**调用方的 A** 仍成立。 */
    double muSq = 0.0;
    for (int64_t j = 0; j < n; ++j) {
        const int64_t imin = (j - klc - kuc > 0) ? (j - klc - kuc) : 0;
        const int64_t imax = (j + klc < n - 1) ? (j + klc) : (n - 1);
        for (int64_t i = imin; i <= imax; ++i) {
            int64_t klo = i - klc;
            if (klo < 0) {
                klo = 0;
            }
            const int64_t kUlo = j - klc - kuc;
            if (klo < kUlo) {
                klo = kUlo;
            }
            const int64_t khi = (i < j) ? i : j;
            double m = 0.0;
            for (int64_t k = klo; k <= khi; ++k) {
                const double lik =
                    (k == i) ? 1.0 : std::fabs(NoPivotGet(band, n, klc, kuc, i, k));
                const double ukj = std::fabs(NoPivotGet(band, n, klc, kuc, k, j));
                m += lik * ukj;
            }
            muSq += m * m;
        }
    }
    const double muNorm = std::sqrt(muSq);
    const double gammaN = xm::linalg::GammaN(n);
    const double bound = (gammaN * muNorm) + std::sqrt(truncSq);
    if (!xm::linalg::AllFinite(band, n * w) || !Xm_IsFinite(bound)) {
        return XM_NUMERIC;
    }

    /* ── 提交（全部结果就绪后一次性写入调用方缓冲）── */
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t r = 0; r < w; ++r) {
            result->lu.data[(j * result->lu.rowStride) + (r * result->lu.colStride)] =
                band[(j * w) + r];
        }
    }
    result->kl = klc;
    result->ku = kuc;
    result->err.abs = bound;
    result->err.rel = 0.0;
    result->cert = XM_CERT_BOUNDED;
    return XM_OK;
}

XmStatus XmLinalg_BandLuNoPivotSolve(const XmLinalgBandLuNoPivotResult* lu,
                                      const XmMatrixView* b, XmMatrixView* x, XmErrBound* err,
                                      XmLinalgResidual* residual)
{
    if ((lu == nullptr) || (b == nullptr) || (x == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((lu->kl < 0) || (lu->ku < 0)) {
        return XM_BAD_PARAM;
    }
    const int64_t n = lu->lu.rows;
    if ((n <= 0) || (lu->lu.data == nullptr)) {
        return XM_BAD_PARAM;
    }
    const int64_t klc = ClampBandHalfWidth(lu->kl, n);
    const int64_t kuc = ClampBandHalfWidth(lu->ku, n);
    const int64_t w = NoPivotWidth(klc, kuc);
    if (lu->lu.cols < w) {
        return XM_BAD_PARAM;
    }
    if ((b->rows != n) || (x->rows != n) || (b->cols != x->cols)) {
        return XM_BAD_PARAM;
    }
    if (x->data == nullptr) {
        return XM_BAD_PARAM;
    }
    const int64_t nr = b->cols;

    Workspace ws;
    const XmStatus wsSt = ws.Init(nullptr, (n * w) + (n * nr) + (2 * n));
    if (wsSt != XM_OK) {
        return wsSt;
    }
    double* band = ws.Alloc(n * w);
    double* work = ws.Alloc(n * nr);
    double* prod = ws.Alloc(2 * n); /* 前半 = z = U·x；后半 = y = L·z */
    if ((band == nullptr) || (work == nullptr) || (prod == nullptr)) {
        return XM_OOM;
    }
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t r = 0; r < w; ++r) {
            band[(j * w) + r] = lu->lu.data[(j * lu->lu.rowStride) + (r * lu->lu.colStride)];
        }
    }

    /* 右端项（无主元 ⇒ 无置换项） */
    for (int64_t j = 0; j < nr; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            work[(i * nr) + j] = b->data[(i * b->rowStride) + (j * b->colStride)];
        }
    }

    /* 前代（L：单位下三角；乘子带宽 kl） */
    for (int64_t j = 0; j < nr; ++j) {
        for (int64_t k = 0; k < n; ++k) {
            const int64_t km = (k + klc < n - 1) ? (k + klc) : (n - 1);
            for (int64_t i = k + 1; i <= km; ++i) {
                work[(i * nr) + j] -=
                    NoPivotGet(band, n, klc, kuc, i, k) * work[(k * nr) + j];
            }
        }
    }
    /* 回代（U：上三角；超对角线最多 kl+ku） */
    for (int64_t j = 0; j < nr; ++j) {
        for (int64_t ii = 0; ii < n; ++ii) {
            const int64_t k = n - 1 - ii;
            double sum = work[(k * nr) + j];
            const int64_t jmax = (k + klc + kuc < n - 1) ? (k + klc + kuc) : (n - 1);
            for (int64_t c = k + 1; c <= jmax; ++c) {
                sum -= NoPivotGet(band, n, klc, kuc, k, c) * work[(c * nr) + j];
            }
            const double d = NoPivotGet(band, n, klc, kuc, k, k);
            if (IsZero(d)) {
                return XM_SINGULAR;
            }
            work[(k * nr) + j] = sum / d;
        }
    }

    /* 残差：b − L·U·x（公开头声明口径；无主元 ⇒ P = I ⇒ 无置换项） */
    double resInf = 0.0;
    double resFrob = 0.0;
    if (residual != nullptr) {
        double maxRes = 0.0;
        double sumSq = 0.0;
        for (int64_t j = 0; j < nr; ++j) {
            /* z = U·x */
            for (int64_t k = 0; k < n; ++k) {
                double s = 0.0;
                const int64_t jmax = (k + klc + kuc < n - 1) ? (k + klc + kuc) : (n - 1);
                for (int64_t c = k; c <= jmax; ++c) {
                    s += NoPivotGet(band, n, klc, kuc, k, c) * work[(c * nr) + j];
                }
                prod[k] = s;
                prod[n + k] = s; /* y 起点 = z */
            }
            /* y = L·z（**矩阵乘积**，不是 L⁻¹·z）⇒ k 递增累加；
             *   ⚠ 累加目标必须读**纯 z**（prod[k]），不能读已累加的 y ⇒ 用两段缓冲 */
            for (int64_t k = 0; k < n; ++k) {
                const double zk = prod[k];
                const int64_t km = (k + klc < n - 1) ? (k + klc) : (n - 1);
                for (int64_t i = k + 1; i <= km; ++i) {
                    prod[n + i] += NoPivotGet(band, n, klc, kuc, i, k) * zk;
                }
            }
            for (int64_t i = 0; i < n; ++i) {
                const double r = b->data[(i * b->rowStride) + (j * b->colStride)] - prod[n + i];
                const double ar = (r < 0.0) ? -r : r;
                if (ar > maxRes) {
                    maxRes = ar;
                }
                sumSq += r * r;
            }
        }
        resInf = maxRes;
        resFrob = std::sqrt(sumSq);
    }

    /* ★ 数值失效守卫（07 篇 §6 锚点 22；03 篇 §5.1）：运算中产生 NaN / ±Inf ⇒
     *   `XM_NUMERIC`。**为什么与 `XM_BAD_PARAM` 可区分**：入参含 NaN 由
     *   `PrecheckMatrix` 拦截（→ `XM_BAD_PARAM`）；这里拦的是**运算中**才产生的
     *   非有限值（入参含 ±Inf 会被放行 ⇒ 03 篇 §5.1 的溢出口径）。
     *   守卫置于**提交之前** ⇒ 失败路径上 x / err / residual 全部保持调用方原值
     *   （22 篇 §3.1 通则：失败不写出参）。 */
    if (!xm::linalg::AllFinite(work, n * nr) || !Xm_IsFinite(resInf) || !Xm_IsFinite(resFrob)) {
        return XM_NUMERIC;
    }

    /* ── 提交 ── */
    for (int64_t j = 0; j < nr; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            x->data[(i * x->rowStride) + (j * x->colStride)] = work[(i * nr) + j];
        }
    }
    if (residual != nullptr) {
        residual->normInf = resInf;
        residual->normFrob = resFrob;
    }
    xm::linalg::FillUnknownBound(err);
    return XM_OK;
}
