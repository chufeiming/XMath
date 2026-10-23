/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgEigen.cpp
 *  模块:   tests/Unit/Linalg/Eigen（L3 稠密线性代数套件） / eigen
 *  职责:   实对称特征值的判据：已知谱 / 不变量交叉 / 残差 / 退化特例 / 确定性 /
 *          误差界 / 负路径 / 未收敛路径（XM_CONVERGENCE 且不写出参）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参照必须与被测走不同的数学路径**（21 篇 §4.1）：MPFR 无 eigenvalue
 *      入口 ⇒ 参照**自造**且不依赖任何被测代码：
 *      ① **已知谱构造**（O1-解析 oracle）：A = Q·Λ·Qᵀ，Q = I − (2/n)·J 在 n 为 2
 *      的幂时**精确正交** ⇒ A 的谱精确等于 Λ ⇒ **参照噪声为 0**（与 numcheck 族
 *      `L3Linalg` 的 `svd_known_spectrum` 配方同源思路）；
 *      ② **不变量交叉**：Σλ = tr(A)、Σλ² = tr(A²)、Πλ = det(A)，其中 tr(A²) 用
 *      测试侧自写的矩阵乘（`lt::Mul`）、det 用**无分数（Bareiss）消元** ⇒ 与被测
 *      的三对角化/QL 路径**不共用误差模式**；
 *      ③ **残差**：‖A·v − λ·v‖₂。
 *
 *      **R2 特征向量没有外部参照 ⇒ 用自洽判据**：残差 + 正交性 + 符号约定 +
 *      「已对角化的对称阵 ⇒ 特征向量回到标准基」。
 *
 *      **R3 确定性用 memcmp 级判据**：同一输入两次调用 ⇒ 特征值与特征向量
 *      **逐位相同**（03 篇 §6；符号约定是位级一致的前提，07 篇 §4.4）。
 *
 *      **R4 未收敛契约必须被确定性触发**（D-71 裁定，订正 D-66 第 ⑤ 条）：QL 迭代
 *      未完全收敛 ⇒ 入口返回 `XM_CONVERGENCE` 且**不写出参**（03 篇 §5.1.1）⇒ 只测
 *      "没触发时的行为"等于没测 ⇒ 用**层内私有入口** `xm::linalg::SymEigenImpl`
 *      注入极小预算（预算不进公共面 ⇒ 公共面零变化）；断言覆盖：返回码、结果结构
 *      四字段**字节级**守值、两个输出缓冲字节未被触碰、正常预算下两态可区分。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头、Linalg/Internal/XmI_Linalg.h（层内私有入口：预算可注入）
 *  导出:   XmTest_LinalgEigen_Run
 *  不变量: 本套件全绿 ⇒ 特征值与已知谱一致、不变量闭合、残差在界内、符号约定
 *          成立、重复调用逐位相同、实测误差不超过库报有效上界、负路径不写出参、
 *          未收敛 ⇒ XM_CONVERGENCE 且结果结构字节级守值
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  补未收敛路径判据（D-71）：层内私有入口注入极小预算 ⇒
 *                      确定性触发 XM_CONVERGENCE，断言结果结构与输出缓冲字节级守值，
 *                      并断言正常预算下两态可区分
 *      2026-10-23  rev1  套件交付（整体替换 R7 波次预登记的占位桩）
 *============================================================================*/

#include "XMath/Linalg/Eigen.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <cmath>
#include <cstdint>
#include <cstring>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Linalg/Internal/XmI_Linalg.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 有界判零（不用浮点 ==；与库内 `xm::linalg::IsZero` 同口径）
bool IsExactZero(double x)
{
    return (x <= 0.0) && (x >= 0.0);
}

/// 构造精确正交阵 Q = I − (2/n)·J（n 为 2 的幂时精确正交；J 为全 1 矩阵）
/// @note QᵀQ = I − (4/n)J + (4/n²)·n·J = I − (4/n)J + (4/n)J = I ⇒ **精确**
void BuildOrthogonalQ(double* q, int64_t n)
{
    for (int64_t i = 0; i < n * n; ++i) {
        q[i] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        q[(i * n) + i] = 1.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            q[(i * n) + j] -= 2.0 / static_cast<double>(n);
        }
    }
}

/// A = Q·Λ·Qᵀ（q 为 n×n 行主序正交阵；lambda 长度 n）
void BuildSymmetricFromSpectrum(const double* q, const double* lambda, int64_t n, double* a)
{
    for (int64_t i = 0; i < n * n; ++i) {
        a[i] = 0.0;
    }
    for (int64_t t = 0; t < n; ++t) {
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                a[(i * n) + j] += lambda[t] * q[(i * n) + t] * q[(j * n) + t];
            }
        }
    }
}

/// 无分数（Bareiss）消元求行列式（**独立的实现**，不与被测共用误差模式）
/// @param[in,out] a n×n 行主序矩阵（就地消元）
/// @return 行列式
/// @note Bareiss 的每步除法都是**整除**的 ⇒ 舍入误差远小于高斯消元；
///       被测路径（Householder 三对角化 + QL）与本路径无共同的误差模式。
double BareissDet(double* a, int64_t n)
{
    double sign = 1.0;
    double prev = 1.0;
    for (int64_t k = 0; k + 1 < n; ++k) {
        int64_t piv = k;
        for (int64_t i = k + 1; i < n; ++i) {
            if (std::fabs(a[(i * n) + k]) > std::fabs(a[(piv * n) + k])) {
                piv = i;
            }
        }
        if (IsExactZero(a[(piv * n) + k])) {
            return 0.0; /* 该列全零 ⇒ 行列式为 0 */
        }
        if (piv != k) {
            for (int64_t j = 0; j < n; ++j) {
                const double t = a[(k * n) + j];
                a[(k * n) + j] = a[(piv * n) + j];
                a[(piv * n) + j] = t;
            }
            sign = -sign;
        }
        const double akk = a[(k * n) + k];
        for (int64_t i = k + 1; i < n; ++i) {
            for (int64_t j = k + 1; j < n; ++j) {
                a[(i * n) + j] = ((a[(i * n) + j] * akk) - (a[(i * n) + k] * a[(k * n) + j])) / prev;
            }
            a[(i * n) + k] = 0.0;
        }
        prev = akk;
    }
    return sign * a[((n - 1) * n) + (n - 1)];
}

/// 特征向量的残差上界：max_j ‖A·v_j − λ_j·v_j‖₂
double MaxResidual(const double* a, int64_t n, const double* values, const XmMatrixView& vectors)
{
    double worst = 0.0;
    for (int64_t j = 0; j < n; ++j) {
        double acc = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (int64_t t = 0; t < n; ++t) {
                s += a[(i * n) + t] * vectors.data[(t * vectors.rowStride) + (j * vectors.colStride)];
            }
            const double r = s - (values[j] * vectors.data[(i * vectors.rowStride) + (j * vectors.colStride)]);
            acc += r * r;
        }
        acc = std::sqrt(acc);
        if (acc > worst) {
            worst = acc;
        }
    }
    return worst;
}

/// 符号约定的违例计数：某列「首个达到最大绝对值的分量」为负 ⇒ 记一次违例
int64_t SignViolations(const XmMatrixView& vectors, int64_t n)
{
    int64_t bad = 0;
    for (int64_t j = 0; j < n; ++j) {
        int64_t best = 0;
        double bestAbs = -1.0;
        for (int64_t i = 0; i < n; ++i) {
            const double a = std::fabs(vectors.data[(i * vectors.rowStride) + (j * vectors.colStride)]);
            if (a > bestAbs) {
                bestAbs = a;
                best = i;
            }
        }
        if (vectors.data[(best * vectors.rowStride) + (j * vectors.colStride)] < 0.0) {
            ++bad;
        }
    }
    return bad;
}

/// 特征向量的列 2-范数与最大偏差（检查归一）
double MaxColumnNormDeviation(const XmMatrixView& vectors, int64_t n)
{
    double worst = 0.0;
    for (int64_t j = 0; j < n; ++j) {
        double acc = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            const double v = vectors.data[(i * vectors.rowStride) + (j * vectors.colStride)];
            acc += v * v;
        }
        acc = std::sqrt(acc);
        const double dev = std::fabs(acc - 1.0);
        if (dev > worst) {
            worst = dev;
        }
    }
    return worst;
}

/// 确定性伪随机对称矩阵（测试侧自带，与库内路径无关）
void FillRandomSymmetric(double* a, int64_t n, uint64_t& state)
{
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = i; j < n; ++j) {
            const double v = lt::NextUniform(state, -1.0, 1.0);
            a[(i * n) + j] = v;
            a[(j * n) + i] = v;
        }
    }
}

} /* namespace */

extern "C" int XmTest_LinalgEigen_Run(void)
{
    xmt::Case c;
    c.Reset();

    const double eps = XM_REAL_EPSILON;

    /* ══ ① 已知谱构造（O1-解析 oracle：参照噪声为 0） ══ */
    {
        const int64_t n = 4; /* 2 的幂 ⇒ Q = I − (2/n)J 精确正交 */
        double q[16];
        double a[16];
        const double lambda[4] = {0.25, 1.0, 1.5, 4.0};
        BuildOrthogonalQ(q, n);
        BuildSymmetricFromSpectrum(q, lambda, n, a);

        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);

        /* 容量查询 */
        XmLinalgQuery qy = {};
        c.Status(XmLinalg_EigenQuery(&av, &qy), XM_OK, "特征值：容量查询成功");
        c.Check(qy.factorRows == n && qy.factorCols == n, "特征值：容量查询：特征向量矩阵 = n×n");
        c.Check(qy.scalarCount == n, "特征值：容量查询：特征值个数 = n");
        c.Check(qy.workspaceWords > 0, "特征值：容量查询：工作区需求数 > 0");

        double vecBuf[16];
        double valBuf[4];
        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vecBuf, n, n, &vv);
        XmLinalgEigenResult res = {};
        res.vectors = vv;
        res.values = valBuf;
        double work[4096];
        const XmStatus st = XmLinalg_SymEigen(&av, work, &res);
        c.Status(st, XM_OK, "特征值：实对称分解成功");
        c.Check(res.valueCount == n, "特征值：结果特征值个数 = n");
        c.Check(res.cert == XM_CERT_BOUNDED, "特征值：全部收敛 ⇒ cert = XM_CERT_BOUNDED");

        /* 升序 */
        bool ascending = true;
        for (int64_t i = 0; i + 1 < n; ++i) {
            if (valBuf[i] > valBuf[i + 1]) {
                ascending = false;
            }
        }
        c.Check(ascending, "特征值：结果按升序排列");

        /* 与已知谱对拍（相对误差 <= 100·eps） */
        for (int64_t i = 0; i < n; ++i) {
            c.Rel("已知谱：特征值相对误差 <= 100·eps（O1-解析 oracle）", valBuf[i], lambda[i], 100.0 * eps,
                  "100·eps（07 篇 §6 锚点 12 的已知谱相对误差口径；构造 Q 精确正交 ⇒ 参照噪声为 0）");
        }

        /* 残差 */
        const double resTol = 64.0 * eps * static_cast<double>(n) * 4.0;
        c.Near("已知谱：残差 ‖A·v − λ·v‖₂ 在界内", MaxResidual(a, n, valBuf, vv), 0.0, resTol,
               "64·eps·n·‖A‖₂（对称谱问题的后向稳定界；实对称矩阵是正规矩阵 ⇒ 前向误差 = 后向误差）");

        /* 归一与符号约定 */
        c.Near("特征向量：列 2-范数为 1（归一）", MaxColumnNormDeviation(vv, n), 0.0, 64.0 * eps,
               "64·eps（正交阵的列范数偏离 1 的量级为舍入误差）");
        c.Check(SignViolations(vv, n) == 0,
                "特征向量：符号约定成立（首个达到最大绝对值的分量非负）");

        /* 误差界：实测误差 <= 库报有效上界（03 篇 §3.1 组合语义） */
        double measured = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            const double dev = std::fabs(valBuf[i] - lambda[i]);
            if (dev > measured) {
                measured = dev;
            }
        }
        const double effective = std::fmax(res.err.abs, res.err.rel * std::fabs(valBuf[0]));
        c.Near("误差界：实测误差 <= 库报有效上界 max(abs, rel×|value|)", measured, 0.0, effective,
               "库报有效上界（03 篇 §3.1 组合语义；err.abs = c·n·eps·‖A‖₂，c = 32）");
    }

    /* ══ ② 不变量交叉：Σλ = tr(A)、Σλ² = tr(A²)、Πλ = det(A) ══ */
    {
        const int64_t n = 5;
        double a[25];
        uint64_t state = 0x5EED1234ABCDULL;
        FillRandomSymmetric(a, n, state);

        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double vecBuf[25];
        double valBuf[5];
        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vecBuf, n, n, &vv);
        XmLinalgEigenResult res = {};
        res.vectors = vv;
        res.values = valBuf;
        double work[4096];
        c.Status(XmLinalg_SymEigen(&av, work, &res), XM_OK, "不变量：随机对称矩阵分解成功");

        /* Σλ 与 tr(A) */
        double sumLam = 0.0;
        double trA = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            sumLam += valBuf[i];
            trA += a[(i * n) + i];
        }
        const double normF = lt::NormFrob(a, n, n);
        c.Near("不变量：Σλ = tr(A)", sumLam, trA, 64.0 * eps * static_cast<double>(n) * normF,
               "64·eps·n·‖A‖_F（特征值求和的舍入界 + 后向误差的累加放大）");

        /* Σλ² 与 tr(A²)（测试侧自写矩阵乘 ⇒ 独立于被测路径） */
        double sq[25];
        lt::Mul(a, n, n, a, n, sq);
        double trA2 = 0.0;
        double sumLam2 = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            trA2 += sq[(i * n) + i];
            sumLam2 += valBuf[i] * valBuf[i];
        }
        c.Near("不变量：Σλ² = tr(A²)", sumLam2, trA2, 256.0 * eps * static_cast<double>(n * n) * normF * normF,
               "256·eps·n²·‖A‖_F²（λ² 的相对误差被 2|λ| 放大；后向误差界按 n² 放大）");

        /* Πλ 与 det(A)（Bareiss 无分数消元 ⇒ 独立实现） */
        double detBuf[25];
        std::memcpy(detBuf, a, sizeof detBuf);
        const double detA = BareissDet(detBuf, n);
        double prodLam = 1.0;
        for (int64_t i = 0; i < n; ++i) {
            prodLam *= valBuf[i];
        }
        c.Rel("不变量：Πλ = det(A)（Bareiss 无分数消元）", prodLam, detA, 1.0e-12,
              "1e-12（n 个特征值的相对误差 100·eps 之和 ≈ n·100·eps = 1.1e-14，留一个数量级余量）");
    }

    /* ══ ③ 随机矩阵族：全部收敛 + 残差在界内 + 符号约定成立 ══ */
    {
        uint64_t state = 0xABCDEF012345ULL;
        int64_t checked = 0;
        int64_t nonConverged = 0;
        int64_t signBad = 0;
        double worstRes = 0.0;
        for (int64_t trial = 0; trial < 200; ++trial) {
            const int64_t n = 4 + (trial % 5); /* 4..8 */
            double a[64];
            FillRandomSymmetric(a, n, state);
            XmMatrixView av;
            XmLinalg_MakeRowMajorView(a, n, n, &av);
            double vecBuf[64];
            double valBuf[8];
            XmMatrixView vv;
            XmLinalg_MakeRowMajorView(vecBuf, n, n, &vv);
            XmLinalgEigenResult res = {};
            res.vectors = vv;
            res.values = valBuf;
            double work[4096];
            const XmStatus st = XmLinalg_SymEigen(&av, work, &res);
            if (st != XM_OK) {
                ++nonConverged;
                continue;
            }
            ++checked;
            signBad += SignViolations(vv, n);
            const double r = MaxResidual(a, n, valBuf, vv);
            if (r > worstRes) {
                worstRes = r;
            }
        }
        c.Check(nonConverged == 0, "随机族：200 组随机对称矩阵全部成功");
        c.Check(checked == 200, "随机族：随机矩阵样本数为 200");
        c.Check(signBad == 0, "随机族：符号约定恒成立（首个最大绝对值分量非负）");
        c.Near("随机族：最大残差在界内", worstRes, 0.0, 64.0 * eps * 8.0 * 4.0,
               "64·eps·n_max·‖A‖₂（对称谱问题的后向稳定界，n_max = 8、‖A‖₂ <= 4）");
    }

    /* ══ ④ 退化与特例：单位阵 / 纯对角阵 / 重复特征值 / 已对角化 ══ */
    {
        /* 单位阵：全部特征值 = 1 */
        const int64_t n = 5;
        double a[25];
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                a[(i * n) + j] = (i == j) ? 1.0 : 0.0;
            }
        }
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double vecBuf[25];
        double valBuf[5];
        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vecBuf, n, n, &vv);
        XmLinalgEigenResult res = {};
        res.vectors = vv;
        res.values = valBuf;
        double work[4096];
        c.Status(XmLinalg_SymEigen(&av, work, &res), XM_OK, "特例：单位阵分解成功");
        for (int64_t i = 0; i < n; ++i) {
            c.Near("特例：单位阵的特征值 = 1", valBuf[i], 1.0, 64.0 * eps,
                   "64·eps（单位阵的谱精确已知，误差只能是舍入）");
        }
    }
    {
        /* 纯对角阵：特征向量应回到标准基（置换后的单位阵） */
        const int64_t n = 5;
        double a[25];
        const double diag[5] = {3.0, -1.0, 2.0, 0.5, 4.0};
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                a[(i * n) + j] = (i == j) ? diag[i] : 0.0;
            }
        }
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double vecBuf[25];
        double valBuf[5];
        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vecBuf, n, n, &vv);
        XmLinalgEigenResult res = {};
        res.vectors = vv;
        res.values = valBuf;
        double work[4096];
        c.Status(XmLinalg_SymEigen(&av, work, &res), XM_OK, "特例：纯对角阵分解成功");
        /* 升序后的特征值 */
        const double sorted[5] = {-1.0, 0.5, 2.0, 3.0, 4.0};
        for (int64_t i = 0; i < n; ++i) {
            c.Near("特例：纯对角阵的特征值（升序）", valBuf[i], sorted[i], 64.0 * eps,
                   "64·eps（对角阵的谱精确已知，误差只能是舍入）");
        }
        /* 特征向量矩阵应是置换矩阵：每列恰有一个分量的绝对值接近 1，其余接近 0 */
        double permDev = 0.0;
        for (int64_t j = 0; j < n; ++j) {
            int64_t unitCount = 0;
            for (int64_t i = 0; i < n; ++i) {
                const double v = vv.data[(i * vv.rowStride) + (j * vv.colStride)];
                const double mag = std::fabs(v);
                if (mag > 0.5) {
                    ++unitCount;
                } else if (mag > 1.0e-12) {
                    permDev = 1.0; /* 非零的非单位分量 ⇒ 不是置换矩阵 */
                }
            }
            if (unitCount != 1) {
                permDev = 1.0;
            }
        }
        c.Check(permDev == 0.0, "特例：纯对角阵的特征向量回到标准基（置换矩阵）");
    }
    {
        /* 重复特征值：Λ = {1, 1, 1, 2}（三重的 1） */
        const int64_t n = 4;
        double q[16];
        double a[16];
        const double lambda[4] = {1.0, 1.0, 1.0, 2.0};
        BuildOrthogonalQ(q, n);
        BuildSymmetricFromSpectrum(q, lambda, n, a);
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double vecBuf[16];
        double valBuf[4];
        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vecBuf, n, n, &vv);
        XmLinalgEigenResult res = {};
        res.vectors = vv;
        res.values = valBuf;
        double work[4096];
        c.Status(XmLinalg_SymEigen(&av, work, &res), XM_OK, "特例：重复特征值分解成功");
        for (int64_t i = 0; i < n; ++i) {
            c.Rel("特例：重复特征值与已知谱一致", valBuf[i], lambda[i], 100.0 * eps,
                  "100·eps（已知谱 oracle；重复特征值不改变谱，只改变特征向量的选取）");
        }
        c.Check(SignViolations(vv, n) == 0, "特例：重复特征值下符号约定仍成立");
    }
    {
        /* 尺度不变性：缩放 1e−8 与 1e+8 ⇒ 特征值同步缩放 */
        const int64_t n = 4;
        uint64_t state = 0x0F1E2D3C4B5AULL;
        double a[16];
        FillRandomSymmetric(a, n, state);
        double base[4] = {0.0, 0.0, 0.0, 0.0};
        for (int64_t s = 0; s < 3; ++s) {
            const double scale = (s == 0) ? 1.0 : ((s == 1) ? 1.0e-8 : 1.0e+8);
            double sa[16];
            for (int64_t i = 0; i < n * n; ++i) {
                sa[i] = a[i] * scale;
            }
            XmMatrixView av;
            XmLinalg_MakeRowMajorView(sa, n, n, &av);
            double vecBuf[16];
            double valBuf[4];
            XmMatrixView vv;
            XmLinalg_MakeRowMajorView(vecBuf, n, n, &vv);
            XmLinalgEigenResult res = {};
            res.vectors = vv;
            res.values = valBuf;
            double work[4096];
            c.Status(XmLinalg_SymEigen(&av, work, &res), XM_OK, "尺度：缩放后分解成功");
            for (int64_t i = 0; i < n; ++i) {
                if (s == 0) {
                    base[i] = valBuf[i];
                } else {
                    c.Near("尺度不变性：特征值随矩阵同步缩放", valBuf[i], base[i] * scale,
                           64.0 * eps * std::fabs(base[i] * scale),
                           "64·eps·|λ|（缩放是精确的 2 的幂乘法 ⇒ 误差只来自算法本身）");
                }
            }
        }
    }

    /* ══ ⑤ 确定性：同一输入两次调用 ⇒ 逐位相同 ══ */
    {
        const int64_t n = 6;
        uint64_t state = 0x13579BDF2468ULL;
        double a[36];
        FillRandomSymmetric(a, n, state);
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double vec1[36];
        double val1[6];
        double vec2[36];
        double val2[6];
        XmMatrixView v1;
        XmMatrixView v2;
        XmLinalg_MakeRowMajorView(vec1, n, n, &v1);
        XmLinalg_MakeRowMajorView(vec2, n, n, &v2);
        XmLinalgEigenResult r1 = {};
        r1.vectors = v1;
        r1.values = val1;
        XmLinalgEigenResult r2 = {};
        r2.vectors = v2;
        r2.values = val2;
        double work[4096];
        c.Status(XmLinalg_SymEigen(&av, work, &r1), XM_OK, "确定性：第一次分解成功");
        c.Status(XmLinalg_SymEigen(&av, work, &r2), XM_OK, "确定性：第二次分解成功");
        c.Check(std::memcmp(val1, val2, sizeof val1) == 0, "确定性：特征值两次调用逐位相同（memcmp）");
        c.Check(std::memcmp(vec1, vec2, sizeof vec1) == 0, "确定性：特征向量两次调用逐位相同（memcmp）");
    }

    /* ══ ⑥ 负路径 ══ */
    {
        /* 非对称 ⇒ XM_DOMAIN（不是「参数错」，是「不在定义域内」） */
        double asym[9] = {1.0, 0.5, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(asym, 3, 3, &av);
        double vecBuf[9];
        double valBuf[3];
        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vecBuf, 3, 3, &vv);
        XmLinalgEigenResult res = {};
        res.vectors = vv;
        res.values = valBuf;
        double work[4096];
        c.Status(XmLinalg_SymEigen(&av, work, &res), XM_DOMAIN, "负路径：非对称输入 ⇒ XM_DOMAIN");

        /* 失败不写出参（22 篇 §3.1） */
        res.valueCount = -12345;
        res.err.abs = lt::kSentinel;
        res.err.rel = lt::kSentinel;
        res.cert = XM_CERT_EXACT;
        c.Status(XmLinalg_SymEigen(&av, work, &res), XM_DOMAIN, "负路径：非对称输入再次失败");
        c.Check(res.valueCount == -12345, "负路径：失败不写 valueCount");
        c.Check(res.err.abs == lt::kSentinel && res.err.rel == lt::kSentinel,
                "负路径：失败不写 err");
        c.Check(res.cert == XM_CERT_EXACT, "负路径：失败不写 cert");

        /* 空指针与非法维度 */
        c.Status(XmLinalg_SymEigen(&av, work, nullptr), XM_BAD_PARAM, "负路径：result 为空 ⇒ 坏参数");
        XmLinalgEigenResult noVec = {};
        noVec.values = valBuf;
        c.Status(XmLinalg_SymEigen(&av, work, &noVec), XM_BAD_PARAM, "负路径：vectors.data 为空 ⇒ 坏参数");
        XmLinalgEigenResult noVal = {};
        noVal.vectors = vv;
        c.Status(XmLinalg_SymEigen(&av, work, &noVal), XM_BAD_PARAM, "负路径：values 为空 ⇒ 坏参数");

        /* 非方阵 ⇒ 坏参数 */
        double rect[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        XmMatrixView rv;
        XmLinalg_MakeRowMajorView(rect, 2, 3, &rv);
        XmLinalgQuery qy = {};
        c.Status(XmLinalg_EigenQuery(&rv, &qy), XM_BAD_PARAM, "负路径：非方阵的容量查询 ⇒ 坏参数");
        c.Status(XmLinalg_EigenQuery(&av, nullptr), XM_BAD_PARAM, "负路径：q 为空 ⇒ 坏参数");

        /* 容量不足 ⇒ XM_OVERFLOW 且写需求数 */
        double smallVec[4];
        double valBuf2[3];
        XmMatrixView sv;
        XmLinalg_MakeRowMajorView(smallVec, 2, 2, &sv);
        XmLinalgEigenResult small = {};
        small.vectors = sv;
        small.values = valBuf2;
        c.Status(XmLinalg_SymEigen(&av, work, &small), XM_OVERFLOW, "负路径：特征向量矩阵过小 ⇒ 溢出");
        c.Check(small.vectors.rows == 3 && small.vectors.cols == 3, "负路径：溢出时写出所需尺寸（需求数）");

        /* NaN 入参 ⇒ 坏参数 */
        double withNan[4] = {1.0, 0.0, 0.0, 1.0};
        withNan[1] = std::nan("");
        XmMatrixView nv;
        XmLinalg_MakeRowMajorView(withNan, 2, 2, &nv);
        XmLinalgEigenResult nres = {};
        nres.vectors = vv;
        nres.values = valBuf;
        c.Status(XmLinalg_SymEigen(&nv, work, &nres), XM_BAD_PARAM, "负路径：入参含 NaN ⇒ 坏参数");

        /* 超出内置覆盖范围 ⇒ 不支持 */
        double dummy[1] = {0.0};
        XmMatrixView bigv;
        XmLinalg_MakeRowMajorView(dummy, 1024, 1024, &bigv);
        XmLinalgQuery bq = {};
        c.Status(XmLinalg_EigenQuery(&bigv, &bq), XM_UNSUPPORTED, "负路径：n = 1024 ⇒ 不支持");

        /* 非对称路径：仍诚实地留桩，且不写出参 */
        XmLinalgEigenResult nres2 = {};
        nres2.vectors = vv;
        nres2.values = valBuf;
        nres2.valueCount = -999;
        c.Status(XmLinalg_NonsymEigen(&av, work, &nres2), XM_NOT_IMPLEMENTED,
                 "负路径：非对称特征值入口仍返回未实现（不得用实对称路径冒充）");
        c.Check(nres2.valueCount == -999, "负路径：非对称入口失败不写出参");
    }

    /* ══ ⑦ 未收敛 ⇒ XM_CONVERGENCE 且不写出参（D-71 裁定） ══
     * **为什么必须能确定性触发**：D-71 裁定「QL 迭代未完全收敛 ⇒ 入口返回
     * XM_CONVERGENCE 且不写出参」（03 篇 §5.1.1）⇒ 只测"没触发时的行为"等于
     * 没测该契约 ⇒ 用**层内私有入口** `xm::linalg::SymEigenImpl` 注入极小预算
     * （公共面不暴露预算 ⇒ 公共面零变化）。 */
    {
        /* 2×2 耦合矩阵：非对角 ⇒ QL 迭代确实要做旋转才能把块分开 */
        double a[4] = {2.0, 1.0, 1.0, 3.0};
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, 2, 2, &av);
        double work[4096];

        /* 哨兵：两个输出缓冲整块填 0xA5 字节 ⇒ 任何写入都看得见 */
        double vecBuf[4];
        double valBuf[2];
        double vecRef[4];
        double valRef[2];
        std::memset(vecBuf, 0xA5, sizeof vecBuf);
        std::memset(valBuf, 0xA5, sizeof valBuf);
        std::memcpy(vecRef, vecBuf, sizeof vecBuf);
        std::memcpy(valRef, valBuf, sizeof valBuf);

        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vecBuf, 2, 2, &vv);
        XmLinalgEigenResult res = {};
        res.vectors = vv;
        res.values = valBuf;
        res.valueCount = -4242;
        res.err.abs = lt::kSentinel;
        res.err.rel = lt::kSentinel;
        res.cert = XM_CERT_EXACT;
        unsigned char before[sizeof(XmLinalgEigenResult)];
        std::memcpy(before, &res, sizeof res);

        /* 预算 = 0 ⇒ 一步都不许走 ⇒ 必然未收敛 */
        const XmStatus st = xm::linalg::SymEigenImpl(&av, work, &res, 0);
        c.Status(st, XM_CONVERGENCE, "未收敛：迭代预算耗尽 ⇒ XM_CONVERGENCE（不是 XM_OK）");
        /* 结果结构四个字段全部保持调用方原值（字节级） */
        c.Check(std::memcmp(before, &res, sizeof res) == 0, "未收敛：结果结构字节级未被改动");
        c.Check(res.valueCount == -4242, "未收敛：不写 valueCount");
        c.Check(res.err.abs == lt::kSentinel && res.err.rel == lt::kSentinel, "未收敛：不写 err");
        c.Check(res.cert == XM_CERT_EXACT, "未收敛：不写 cert");
        /* 输出缓冲的字节也未被触碰 */
        c.Check(std::memcmp(vecRef, vecBuf, sizeof vecBuf) == 0, "未收敛：不写特征向量缓冲");
        c.Check(std::memcmp(valRef, valBuf, sizeof valBuf) == 0, "未收敛：不写特征值缓冲");

        /* 两态可区分：同一输入在正常预算下 ⇒ XM_OK + cert = BOUNDED
         * （防止"恒红"或"恒绿"） */
        double vecOk[4];
        double valOk[2];
        XmMatrixView vok;
        XmLinalg_MakeRowMajorView(vecOk, 2, 2, &vok);
        XmLinalgEigenResult ok = {};
        ok.vectors = vok;
        ok.values = valOk;
        c.Status(XmLinalg_SymEigen(&av, work, &ok), XM_OK, "未收敛：正常预算下同一输入分解成功");
        c.Check(ok.cert == XM_CERT_BOUNDED, "未收敛：正常预算 ⇒ cert = XM_CERT_BOUNDED");
        c.Check(ok.valueCount == 2, "未收敛：正常预算 ⇒ 写出 2 个特征值");
        /* [[2,1],[1,3]] 的谱 = (5 ∓ √5)/2 */
        const double lamLo = 0.5 * (5.0 - std::sqrt(5.0));
        const double lamHi = 0.5 * (5.0 + std::sqrt(5.0));
        c.Near("未收敛：正常预算的特征值与解析谱一致（λ 低）", valOk[0], lamLo, 64.0 * eps * 4.0,
               "64·eps·‖A‖₂（对称谱问题的后向稳定界；‖A‖₂ = 4）");
        c.Near("未收敛：正常预算的特征值与解析谱一致（λ 高）", valOk[1], lamHi, 64.0 * eps * 4.0,
               "64·eps·‖A‖₂（对称谱问题的后向稳定界；‖A‖₂ = 4）");
    }

    return c.Report("LinalgEigen");
}
