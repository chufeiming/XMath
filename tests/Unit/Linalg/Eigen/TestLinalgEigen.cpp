/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgEigen.cpp
 *  模块:   tests/Unit/Linalg/Eigen（L3 稠密线性代数套件） / eigen
 *  职责:   实对称特征值的判据（已知谱 / 不变量交叉 / 残差 / 退化特例 / 确定性 /
 *          误差界 / 负路径 / 未收敛路径）+ **非对称特征值（实 Schur）的判据**
 *          （相似性残差 / long double 参照 / 亏特征值样本 / 口径诚实性 / 位级可复现 /
 *            全谱不变量 / 未收敛路径）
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
 *
 *      **R5 非对称路径（D-73）：相似性残差走白盒入口**：公共面**不返回** Schur 形式
 *      T 与变换 Q（D-73 ⑦：公共面最小化）⇒ 相似性残差只能由层内私有入口
 *      `xm::linalg::NonsymEigenImpl` 顺带取出 T 与 Q 后核对 ⇒ 断言的是**后向尺度**
 *      （`‖A·Q − Q·T‖_inf ≤ 64·eps·‖A‖_inf·n`），**不是**任何特征值的前向界。
 *
 *      **R6 口径诚实性断言（锚点 47）**：构造「后向残差极小但特征值相对扰动 O(1)」的
 *      样本（`A = [[2,1],[0,2]]`，扰动 `eps·[[0,0],[1,0]]` ⇒ 特征值移动 `√eps`）⇒
 *      断言 `err.abs` 落在**后向尺度**上，**且**实测移动量远大于 `err.abs` ⇒ 把
 *      `err.abs` 读成「特征值前向界」会被反例推翻（D-73 ③ 的订正版）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头、Linalg/Internal/XmI_Linalg.h（层内私有入口：预算可注入）
 *  导出:   XmTest_LinalgEigen_Run
 *  不变量: 本套件全绿 ⇒ 特征值与已知谱一致、不变量闭合、残差在界内、符号约定
 *          成立、重复调用逐位相同、实测误差不超过库报有效上界、负路径不写出参、
 *          未收敛 ⇒ XM_CONVERGENCE 且结果结构字节级守值；**非对称路径**的相似性
 *          残差在界内、2×2 块特征值与 long double 参照一致、亏特征值样本给出重根
 *          且置位病态标志、误差界落在后向尺度、全谱不变量闭合、**零值分支
 *          （`‖A‖_inf = 0`）给出 `cert = XM_CERT_EXACT` 且 `err = {0,0}`**
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev7  ★ **锚点 52（新增）：迭代中产生 NaN / ±Inf ⇒ `XM_NUMERIC`**
 *                      —— 样本 = 元素量级 ~1e200 的 4×4 方阵（双移位多项式的
 *                      `scale · scale` 溢出成 Inf ⇒ 迭代中产生 NaN/Inf）⇒ 断言报
 *                      `XM_NUMERIC`（**不是** `XM_CONVERGENCE`）且结果结构**字节级**
 *                      守值；附对照：同结构但量级正常 ⇒ 必须 `XM_OK`。
 *                      ★ **动机**：两条失败码都「不写出参」⇒ 只看「没写出参」**分不出
 *                      成因** ⇒ 必须把「哪个码」钉住。
 *      2026-10-24  rev6  ★ **锚点 51 的断言强度提升（零值分支的「精确为零」改成逐位
 *                      判定）**：原断言用 `Near(…, tol = 0)`（等价于「差值 ≤ 0」⇒
 *                      实质是浮点相等比较）⇒ 按本仓纪律（「精确比较用逐位/交叉相乘，
 *                      不得用浮点 ==」）**追加**四条**位模式**断言：用 `xmt::UlpKey`
 *                      比较 IEEE-754 的单调序键 ⇒ 「位模式恰为 +0.0」⇒ 连 `-0.0` 与
 *                      非规格化数都被排除（`Ulp(…, 0)` 抓不到 `-0.0`，因为 IEEE 认为
 *                      `-0.0 == +0.0` ⇒ 位级判定必须用 `UlpKey`）。
 *                      ★ 原 `Near` 断言**保留**（框架要求数值断言必须带 `tolSrc`）。
 *      2026-10-24  rev5  ★ **锚点 51（新增）：零值分支的 `cert` 档位** —— `‖A‖_inf = 0`
 *                      ⇒ `A = 0` ⇒ `err = {0,0}` ⇒ 按 03 篇 §3.1「上界为 0 ⇒ 必须
 *                      EXACT」断言 `cert == XM_CERT_EXACT` 且 `err.abs == err.rel == 0`
 *                      （附对照：非零矩阵仍为 `XM_CERT_BOUNDED` ⇒ 零值分支不外溢）。
 *      2026-10-24  rev4  ★ **测试自身的三个缺陷修正**（被测路径返工后暴露）：
 *                      ① 锚点 44 的 6×6 输入矩阵**从未初始化**（栈上垃圾值 ⇒ 入参
 *                         含 NaN ⇒ 入口按契约拒收）⇒ 改为确定性伪随机填充；
 *                      ② 锚点 45 的 2×2 块第二对角元写到了**越界下标** `a[n·n+1]`
 *                         （`double a[25]` 的第 26 个元素 ⇒ 栈越界写 + 样本矩阵与
 *                         参照不一致）⇒ 改为 `a[n+1]`；③ 锚点 48 的 `memcmp` 覆盖
 *                         **整块缓冲**（含 `valueCount` 之后**未被写入**的尾部 ⇒ 把
 *                         栈上未初始化内容也纳入判定）⇒ 改为只比较契约覆盖的前
 *                         `valueCount` 项。
 *      2026-10-24  rev3  非对称路径（D-73）判据落地：锚点 44（相似性残差，白盒
 *                      入口取 T 与 Q）/ 45（2×2 块 vs long double 参照）/ 46（亏特征值
 *                      样本：重根 + defectiveSuspect）/ 47（口径诚实性：err.abs 是
 *                      后向尺度，前向读法被反例推翻）/ 48（位级可复现）/ 49（全谱
 *                      不变量：Σλ = tr(A)、Πλ = det(A)）/ 50（未收敛 ⇒
 *                      XM_CONVERGENCE 且一个字段都不写）；并把原「非对称入口留桩」
 *                      的断言改为「必须成功」+ 负路径族
 *      2026-10-23  rev2  补未收敛路径判据（D-71）：层内私有入口注入极小预算 ⇒
 *                      确定性触发 XM_CONVERGENCE，断言结果结构与输出缓冲字节级守值，
 *                      并断言正常预算下两态可区分
 *      2026-10-23  rev1  套件交付（整体替换 R7 波次预登记的占位桩）
 *============================================================================*/

#include "XMath/Linalg/Eigen.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <cmath>
#include <cstddef>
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

/// 确定性伪随机**非对称**矩阵（测试侧自带，与库内路径无关）
void FillRandomNonsym(double* a, int64_t n, uint64_t& state)
{
    for (int64_t i = 0; i < n * n; ++i) {
        a[i] = lt::NextUniform(state, -1.0, 1.0);
    }
}

/// 差矩阵的无穷范数（逐行绝对值之和的最大者；串行累加）
double InfNormOfDiff(const double* a, const double* b, int64_t n)
{
    double worst = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        double s = 0.0;
        for (int64_t j = 0; j < n; ++j) {
            s += std::fabs(a[(i * n) + j] - b[(i * n) + j]);
        }
        if (s > worst) {
            worst = s;
        }
    }
    return worst;
}

/// 报告列表所代表的**全谱**（补回复共轭对的另一半）的重数
int64_t FullSpectrumCount(const XmLinalgNonsymResult& res, const double* im)
{
    int64_t count = res.valueCount;
    for (int64_t i = 0; i < res.valueCount; ++i) {
        if (im[i] > 0.0) {
            ++count; /* 共轭对的另一半 */
        }
    }
    return count;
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

        /* 非对称路径：负路径（签名已改：第三形参 = XmLinalgNonsymResult*） */
        double reBuf[3];
        double imBuf[3];
        XmLinalgNonsymResult nres2 = {};
        nres2.realParts = reBuf;
        nres2.imagParts = imBuf;
        nres2.valueCount = -999;
        c.Status(XmLinalg_NonsymEigen(&av, work, &nres2), XM_OK,
                 "负路径：非对称特征值入口已实现（不再是留桩）");
        c.Check(nres2.valueCount == av.rows, "负路径：非对称入口给出 n 个特征值");
        XmLinalgNonsymResult nbad = {};
        nbad.realParts = reBuf;
        nbad.imagParts = imBuf;
        c.Status(XmLinalg_NonsymEigen(&av, work, &nbad), XM_OK,
                 "负路径：非对称入口正常输入仍成功");
        c.Status(XmLinalg_NonsymEigen(&av, work, nullptr), XM_BAD_PARAM,
                 "负路径：非对称入口 result 为空 ⇒ 坏参数");
        XmLinalgNonsymResult nnoRe = {};
        nnoRe.imagParts = imBuf;
        c.Status(XmLinalg_NonsymEigen(&av, work, &nnoRe), XM_BAD_PARAM,
                 "负路径：非对称入口 realParts 为空 ⇒ 坏参数");
        XmLinalgNonsymResult nnoIm = {};
        nnoIm.realParts = reBuf;
        c.Status(XmLinalg_NonsymEigen(&av, work, &nnoIm), XM_BAD_PARAM,
                 "负路径：非对称入口 imagParts 为空 ⇒ 坏参数");
        /* 非方阵 ⇒ 坏参数 */
        c.Status(XmLinalg_NonsymEigen(&rv, work, &nres2), XM_BAD_PARAM,
                 "负路径：非对称入口收到非方阵 ⇒ 坏参数");
        /* NaN 入参 ⇒ 坏参数 */
        XmLinalgNonsymResult nnan = {};
        nnan.realParts = reBuf;
        nnan.imagParts = imBuf;
        c.Status(XmLinalg_NonsymEigen(&nv, work, &nnan), XM_BAD_PARAM,
                 "负路径：非对称入口入参含 NaN ⇒ 坏参数");
        /* 失败不写出参 */
        XmLinalgNonsymResult nfail = {};
        nfail.valueCount = -777;
        nfail.err.abs = lt::kSentinel;
        nfail.err.rel = lt::kSentinel;
        nfail.cert = XM_CERT_EXACT;
        c.Status(XmLinalg_NonsymEigen(&av, work, &nfail), XM_BAD_PARAM,
                 "负路径：非对称入口坏参数再次失败（realParts 仍为空）");
        c.Check(nfail.valueCount == -777, "负路径：非对称入口失败不写 valueCount");
        c.Check(nfail.err.abs == lt::kSentinel && nfail.err.rel == lt::kSentinel,
                "负路径：非对称入口失败不写 err");
        c.Check(nfail.cert == XM_CERT_EXACT, "负路径：非对称入口失败不写 cert");
        /* 超出内置覆盖范围 ⇒ 不支持（n = 1024；复用上面已构造的 bigv 视图） */
        XmLinalgNonsymResult nbig = {};
        nbig.realParts = reBuf;
        nbig.imagParts = imBuf;
        nbig.valueCount = -777;
        c.Status(XmLinalg_NonsymEigen(&bigv, work, &nbig), XM_UNSUPPORTED,
                 "负路径：非对称入口 n = 1024 ⇒ 不支持");
        c.Check(nbig.valueCount == -777, "负路径：非对称入口超范围失败不写出参");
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

    /* ══ ⑧ 非对称路径（D-73）：验收锚点 44–48 ══ */

    /* ── 锚点 44：相似性残差（**后向，主判据**） ──
     * **为什么走层内私有入口**：公共面**不返回** Schur 形式 T 与变换 Q（D-73 ⑦：
     * 公共面最小化）⇒ 该残差只能由白盒断言验证 ⇒ 走层内私有入口
     * `xm::linalg::NonsymEigenImpl`（可顺带取出 T 与 Q）。
     * **容差来源**：Householder Hessenberg 化 + QR 后向稳定界的保守取用
     * （07 篇 §6 锚点 44：`64·eps·‖A‖_inf·n`）。 */
    {
        const int64_t n = 6;
        double a[36];
        uint64_t seed44 = 0x13579BDF2468ULL;
        FillRandomNonsym(a, n, seed44);
        double schur[36];
        double trans[36];
        double aq[36];
        double qt[36];
        double work[16384];
        double re[6];
        double im[6];
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        XmLinalgNonsymResult res = {};
        res.realParts = re;
        res.imagParts = im;
        const XmStatus st =
            xm::linalg::NonsymEigenImpl(&av, work, &res, 60, schur, trans);
        c.Status(st, XM_OK, "锚点 44：白盒入口分解成功");
        /* 残差 ‖A·Q − Q·T‖_inf（测试侧自写矩阵乘 ⇒ 独立于被测路径） */
        lt::Mul(a, n, n, trans, n, aq);
        lt::Mul(trans, n, n, schur, n, qt);
        const double normA = lt::NormInf(a, n, n);
        const double residual = InfNormOfDiff(aq, qt, n);
        c.Near("锚点 44：相似性残差 ‖A·Q − Q·T‖_inf 在界内", residual, 0.0,
               64.0 * eps * static_cast<double>(n) * normA,
               "64·eps·‖A‖_inf·n（Householder + QR 后向稳定界的保守取用；D-73 ⑦①）");
        /* 误差界口径：报出的 err.abs 就是这个后向残差的允许量（≥ δ，不是「恒为 δ」） */
        c.Check(res.err.abs >= 0.0, "锚点 44：err.abs 非负（03 篇 §3.1）");
        c.Near("锚点 44：err.abs 与残差判据同口径（c·eps·n·‖A‖_inf）", res.err.abs,
               64.0 * eps * static_cast<double>(n) * normA, 1e-12 * (64.0 * eps * n * normA),
               "err.abs = c·eps·n·‖A‖_inf，c = 64、f(n) = n；‖A‖_inf 取**原矩阵**");
        /* 有效上界（03 篇 §3.1 组合语义）不小于 δ */
        double effective = 0.0;
        for (int64_t i = 0; i < res.valueCount; ++i) {
            const double e = std::fmax(res.err.abs, res.err.rel * std::fabs(re[i]));
            if (e > effective) {
                effective = e;
            }
        }
        c.Check(effective >= res.err.abs, "锚点 44：有效上界 ≥ δ（03 篇 §3.1 组合语义）");
    }
    {
        /* 锚点 44（续）：随机非对称族上的残差上界（n = 4..8，20 组） */
        uint64_t state = 0x1234ABCD5678ULL;
        double worstRatio = 0.0;
        int64_t checked = 0;
        for (int64_t trial = 0; trial < 20; ++trial) {
            const int64_t n = 4 + (trial % 5);
            double a[64];
            double schur[64];
            double trans[64];
            double aq[64];
            double qt[64];
            double work[16384];
            double re[8];
            double im[8];
            FillRandomNonsym(a, n, state);
            XmMatrixView av;
            XmLinalg_MakeRowMajorView(a, n, n, &av);
            XmLinalgNonsymResult res = {};
            res.realParts = re;
            res.imagParts = im;
            const XmStatus st = xm::linalg::NonsymEigenImpl(&av, work, &res, 60, schur, trans);
            if (st != XM_OK) {
                continue;
            }
            ++checked;
            lt::Mul(a, n, n, trans, n, aq);
            lt::Mul(trans, n, n, schur, n, qt);
            const double normA = lt::NormInf(a, n, n);
            const double residual = InfNormOfDiff(aq, qt, n);
            const double allowed = 64.0 * eps * static_cast<double>(n) * normA;
            const double ratio = residual / allowed;
            if (ratio > worstRatio) {
                worstRatio = ratio;
            }
        }
        c.Check(checked == 20, "锚点 44（续）：20 组随机非对称矩阵全部成功");
        c.Check(worstRatio <= 1.0, "锚点 44（续）：随机族的相似性残差全部在界内");
    }

    /* ── 锚点 45：2×2 块特征值 vs **独立高精度参照**（long double） ──
     * **参照必须与被测走不同的数学路径**（21 篇 §4.1）：被测走「平衡 + Hessenberg +
     * Francis 双移位」；参照走 **long double 的 2×2 解析公式**（不调用被测路径任何
     * 代码 ⇒ 不得用被测路径反推参照）。long double 的相对误差 ≤ 2^-64 ⇒ 比被测
     * 路径的 2^-53 小约 11 个数量级 ⇒ 参照噪声远低于被测误差。
     * **样本构造**：块对角阵（一个 2×2 块 + 若干 1×1 块）⇒ 其谱**解析已知** ⇒
     * 2×2 块的特征值由 long double 公式给出。 */
    {
        const int64_t n = 5;
        double a[25];
        for (int64_t i = 0; i < n * n; ++i) {
            a[i] = 0.0;
        }
        /* 2×2 块：b·c < 0 ⇒ 一对共轭复特征值 */
        const double b11 = 1.5;
        const double b12 = 2.0;
        const double b21 = -3.0;
        const double b22 = -0.5;
        a[0] = b11;
        a[1] = b12;
        a[n + 0] = b21;
        a[n + 1] = b22; /* 行主序下标：(1,1) ⇒ n + 1（不是 n·n + 1） */
        /* 三个 1×1 块（已按升序排 ⇒ 预期输出顺序可判） */
        a[(2 * n) + 2] = -2.0;
        a[(3 * n) + 3] = 0.75;
        a[(4 * n) + 4] = 5.0;

        /* 参照（long double）：2×2 块的特征值 */
        const long double la = static_cast<long double>(b11);
        const long double lb = static_cast<long double>(b12);
        const long double lc = static_cast<long double>(b21);
        const long double ld = static_cast<long double>(b22);
        const long double lhalf = 0.5L * (la + ld);
        const long double ldiff = 0.5L * (la - ld);
        const long double ldisc = ldiff * ldiff + lb * lc;
        const long double lrefRe = static_cast<long double>(lhalf);
        const long double lrefIm = std::sqrt(-ldisc);
        /* long double 自身的相对误差 ≤ 2^-64 ⇒ 转 double 时的舍入远小于判据 */
        const double refRe = static_cast<double>(lrefRe);
        const double refIm = static_cast<double>(lrefIm);

        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double re[8];
        double im[8];
        double work[16384];
        XmLinalgNonsymResult res = {};
        res.realParts = re;
        res.imagParts = im;
        const XmStatus st = XmLinalg_NonsymEigen(&av, work, &res);
        c.Status(st, XM_OK, "锚点 45：含 2×2 块的矩阵分解成功");
        const double normA = lt::NormInf(a, n, n);
        const double tol = 1e-12 * normA;
        /* 复共轭对只输出虚部 ≥ 0 的那一个 ⇒ 列表长度 = n − 1 = 4 */
        c.Check(res.valueCount == 4, "锚点 45：复共轭对只输出一个 ⇒ 列表长度 = n − 1");
        /* 排序：(实部升序, 虚部升序) ⇒ 复特征值按实部插在实特征值之间 */
        bool sorted = true;
        for (int64_t i = 0; i + 1 < res.valueCount; ++i) {
            const bool sameRe = !(re[i + 1] < re[i]);
            const bool okOrder = (re[i] < re[i + 1]) || (sameRe && (im[i] <= im[i + 1]));
            if (!okOrder) {
                sorted = false;
            }
        }
        c.Check(sorted, "锚点 45：输出按 (实部升序, 虚部升序) 排列");
        /* 找出复特征值那一项（虚部 > 0）并与参照比较 */
        int64_t found = -1;
        for (int64_t i = 0; i < res.valueCount; ++i) {
            if (im[i] > 0.0) {
                found = i;
                break;
            }
        }
        c.Check(found >= 0, "锚点 45：列表中存在虚部 > 0 的复特征值");
        if (found >= 0) {
            c.Near("锚点 45：2×2 块特征值实部与 long double 参照一致", re[found], refRe, tol,
                   "1e-12·‖A‖_inf（参照 = long double 解析公式，相对误差 ≤ 2^-64，"
                   "比被测路径的 2^-53 小约 11 个数量级）");
            c.Near("锚点 45：2×2 块特征值虚部与 long double 参照一致", im[found], refIm, tol,
                   "1e-12·‖A‖_inf（参照 = long double 解析公式，相对误差 ≤ 2^-64，"
                   "比被测路径的 2^-53 小约 11 个数量级）");
        }
        /* 三个实特征值与解析值一致 */
        const double expectReal[3] = {-2.0, 0.75, 5.0};
        int64_t matched = 0;
        for (int64_t k = 0; k < 3; ++k) {
            for (int64_t i = 0; i < res.valueCount; ++i) {
                if (IsExactZero(im[i]) && (std::fabs(re[i] - expectReal[k]) <= tol)) {
                    ++matched;
                    break;
                }
            }
        }
        c.Check(matched == 3, "锚点 45：三个实特征值与解析值一致");
    }

    /* ── 锚点 46：亏特征值样本 `A = [[2,1],[0,2]]` ──
     * **判据**：特征值 = 2, 2（**重根，不得**给成 `2 ± δ`）⇒ 且 `defectiveSuspect`
     * 必被置位（近重 / 亏特征值迹象用**独立字段**表达，不塞进 cert；D-73 ④）。 */
    {
        double a[4] = {2.0, 1.0, 0.0, 2.0};
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, 2, 2, &av);
        double re[4];
        double im[4];
        double work[16384];
        XmLinalgNonsymResult res = {};
        res.realParts = re;
        res.imagParts = im;
        const XmStatus st = XmLinalg_NonsymEigen(&av, work, &res);
        c.Status(st, XM_OK, "锚点 46：亏特征值样本分解成功");
        c.Check(res.valueCount == 2, "锚点 46：报告 2 个特征值");
        const double tol = 64.0 * eps * 4.0;
        c.Near("锚点 46：特征值之一 = 2（重根）", re[0], 2.0, tol,
               "64·eps·‖A‖_inf（谱精确已知：2, 2）");
        c.Near("锚点 46：特征值之二 = 2（重根，不得给成 2 ± δ）", re[1], 2.0, tol,
               "64·eps·‖A‖_inf（谱精确已知：2, 2）");
        c.Near("锚点 46：两个特征值互差 = 0（不得分裂成 2 ± δ）", re[1] - re[0], 0.0, tol,
               "64·eps·‖A‖_inf（重根 ⇒ 两个特征值必须完全重合）");
        c.Check(IsExactZero(im[0]) && IsExactZero(im[1]), "锚点 46：重根的虚部为 0");
        c.Check(res.defectiveSuspect == 1, "锚点 46：defectiveSuspect 被置位");
        c.Check(res.cert == XM_CERT_BOUNDED, "锚点 46：cert = XM_CERT_BOUNDED（病态不塞进 cert）");
        c.Check(res.minPairGap <= res.err.abs, "锚点 46：谱间距落在后向误差尺度内");
    }

    /* ── 锚点 47：口径诚实性（**断言的是文档承诺的语义**） ──
     * 构造「后向残差极小但特征值相对扰动 O(1)」的样本：`A = [[2,1],[0,2]]` 的后向
     * 残差极小（后向稳定），但它的**特征值对扰动极其敏感**：`A + eps·[[0,0],[1,0]]`
     * 的特征值为 `2 ± √eps` ⇒ 扰动量级是 `√eps` 而不是 `eps` ⇒ ⇒ 若把 `err.abs`
     * 读成「特征值的前向界」就是**错的**。
     * ⇒ 断言 ①：`err.abs` 落在**后向尺度**上（与 c·eps·‖A‖_inf·f(n) 同量级）；
     * ⇒ 断言 ②：实测的特征值移动量 **远大于** `err.abs` ⇒ 证明「前向读法」被反例
     * 推翻 ⇒ `err.abs` 只能、且必须被读成**后向尺度**。 */
    {
        double a[4] = {2.0, 1.0, 0.0, 2.0};
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, 2, 2, &av);
        double re[4];
        double im[4];
        double work[16384];
        XmLinalgNonsymResult res = {};
        res.realParts = re;
        res.imagParts = im;
        c.Status(XmLinalg_NonsymEigen(&av, work, &res), XM_OK, "锚点 47：样本分解成功");
        const double normA = lt::NormInf(a, 2, 2);
        const double backward = 64.0 * eps * 2.0 * normA;
        c.Check(res.err.abs <= backward, "锚点 47：err.abs 落在后向尺度上（≤ c·eps·n·‖A‖_inf）");
        c.Check(res.err.abs >= backward * 0.5,
                "锚点 47：err.abs 与后向尺度同量级（不是别的量纲）");
        /* 扰动样本：A + eps·[[0,0],[1,0]] ⇒ 特征值 2 ± √eps */
        const double epsPert = 1e-8;
        double ap[4] = {2.0, 1.0, epsPert, 2.0};
        XmMatrixView apv;
        XmLinalg_MakeRowMajorView(ap, 2, 2, &apv);
        double rep[4];
        double imp[4];
        XmLinalgNonsymResult pres = {};
        pres.realParts = rep;
        pres.imagParts = imp;
        c.Status(XmLinalg_NonsymEigen(&apv, work, &pres), XM_OK, "锚点 47：扰动样本分解成功");
        const double move = std::fabs(rep[0] - res.realParts[0]);
        c.Check(move > res.err.abs * 1e6,
                "锚点 47：特征值移动量远大于 err.abs ⇒ 前向读法被反例推翻（err.abs 只能读成后向尺度）");
        c.Check(move <= 1e-3,
                "锚点 47：特征值移动量级 = √eps = 1e-4（与理论一致）");
    }

    /* ── 锚点 48：位级可复现（同一输入两次调用 ⇒ 逐位相同） ── */
    {
        const int64_t n = 5;
        uint64_t state = 0x0BADF00D1234ULL;
        double a[25];
        FillRandomNonsym(a, n, state);
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double re1[8];
        double im1[8];
        double re2[8];
        double im2[8];
        double work[16384];
        XmLinalgNonsymResult r1 = {};
        r1.realParts = re1;
        r1.imagParts = im1;
        XmLinalgNonsymResult r2 = {};
        r2.realParts = re2;
        r2.imagParts = im2;
        c.Status(XmLinalg_NonsymEigen(&av, work, &r1), XM_OK, "锚点 48：第一次调用成功");
        c.Status(XmLinalg_NonsymEigen(&av, work, &r2), XM_OK, "锚点 48：第二次调用成功");
        c.Check(r1.valueCount == r2.valueCount, "锚点 48：两次调用的特征值个数相同");
        /* 只比较**契约覆盖**的前 `valueCount` 项：公共面承诺「前 valueCount 项是特征值」，
         * `valueCount` 之后的槽位不在契约内 ⇒ 比较整块缓冲会把**未被写入**的尾部
         * （栈上未初始化内容）也纳入判定 ⇒ 那是测试自身的缺陷，不是被测路径的缺陷。 */
        const std::size_t used = sizeof(double) * static_cast<std::size_t>(r1.valueCount);
        c.Check(std::memcmp(re1, re2, used) == 0,
                "锚点 48：特征值实部两次调用逐位相同（memcmp）");
        c.Check(std::memcmp(im1, im2, used) == 0,
                "锚点 48：特征值虚部两次调用逐位相同（memcmp）");
        c.Check(std::memcmp(&r1.err, &r2.err, sizeof(XmErrBound)) == 0,
                "锚点 48：误差界两次调用逐位相同（memcmp）");
        c.Check(r1.minPairGap == r2.minPairGap, "锚点 48：谱间距两次调用逐位相同");
        c.Check(r1.defectiveSuspect == r2.defectiveSuspect, "锚点 48：病态标志两次调用相同");
    }

    /* ── 锚点 49（补充）：全谱不变量交叉（Σλ = tr(A)、Πλ = det(A)） ──
     * **参照必须与被测走不同的数学路径**：det(A) 由测试侧的**无分数（Bareiss）消元**
     * 给出（与被测的 Hessenberg + Francis 双移位路径不共用任何一步算术）⇒ 谱的
     * 整体正确性被独立地钉住（不仅是 2×2 块）。复共轭对按 `λ·λ̄ = |λ|²` 计入。 */
    {
        uint64_t state = 0x0F1E2D3C4B5AULL;
        int64_t checked = 0;
        int64_t nonConverged = 0;
        int64_t multBad = 0;
        double worstTrace = 0.0;
        double worstDet = 0.0;
        for (int64_t trial = 0; trial < 20; ++trial) {
            const int64_t n = 4 + (trial % 5);
            double a[64];
            double work[16384];
            double re[8];
            double im[8];
            FillRandomNonsym(a, n, state);
            XmMatrixView av;
            XmLinalg_MakeRowMajorView(a, n, n, &av);
            XmLinalgNonsymResult res = {};
            res.realParts = re;
            res.imagParts = im;
            const XmStatus st = XmLinalg_NonsymEigen(&av, work, &res);
            if (st != XM_OK) {
                ++nonConverged;
                continue;
            }
            ++checked;
            if (FullSpectrumCount(res, im) != n) {
                ++multBad; /* 复共轭对补回另一半后，代数重数必须回到 n */
            }
            /* Σλ（全谱）与 tr(A) */
            double sumLam = 0.0;
            double prodLam = 1.0;
            for (int64_t i = 0; i < res.valueCount; ++i) {
                if (im[i] > 0.0) {
                    sumLam += 2.0 * re[i]; /* 共轭对：两个实部之和 = 2·Re */
                    const double mag2 = (re[i] * re[i]) + (im[i] * im[i]);
                    prodLam *= mag2;      /* λ·λ̄ = |λ|² */
                } else {
                    sumLam += re[i];
                    prodLam *= re[i];
                }
            }
            double trA = 0.0;
            for (int64_t i = 0; i < n; ++i) {
                trA += a[(i * n) + i];
            }
            const double normF = lt::NormFrob(a, n, n);
            const double traceDev = std::fabs(sumLam - trA) / (64.0 * eps * static_cast<double>(n) * normF);
            if (traceDev > worstTrace) {
                worstTrace = traceDev;
            }
            /* det(A)（Bareiss 无分数消元 ⇒ 独立实现） */
            double detBuf[64];
            std::memcpy(detBuf, a, sizeof(double) * static_cast<size_t>(n * n));
            const double detA = BareissDet(detBuf, n);
            const double detRel = std::fabs(prodLam - detA) / std::fabs(detA);
            if (detRel > worstDet) {
                worstDet = detRel;
            }
        }
        c.Check(nonConverged == 0, "锚点 49：20 组随机非对称矩阵全部收敛");
        c.Check(checked == 20, "锚点 49：随机非对称样本数为 20");
        c.Check(multBad == 0, "锚点 49：全谱代数重数 = n（复共轭对补回另一半）");
        c.Check(worstTrace <= 1.0, "锚点 49：Σλ = tr(A)（全谱不变量）");
        c.Check(worstDet <= 1e-10, "锚点 49：Πλ = det(A)（Bareiss 参照）");
    }

    /* ── 锚点 50（补充）：未收敛 ⇒ XM_CONVERGENCE 且**一个字段都不写** ──
     * **确定性触发方式**：迭代预算不进公共面（公共面零变化）⇒ 由层内私有入口
     * `xm::linalg::NonsymEigenImpl` 注入**极小预算** ⇒ 白盒测试必然走到该分支
     * （D-71 / D-73 ⑤ 同一口径）。 */
    {
        /* 3×3 且非三角形 ⇒ 确实需要 QR 迭代才能分开块 */
        double a[9] = {4.0, 1.0, 0.5, 2.0, 3.0, 1.0, 0.25, 2.0, 5.0};
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, 3, 3, &av);
        double work[16384];
        double re[4];
        double im[4];
        XmLinalgNonsymResult res = {};
        res.realParts = re;
        res.imagParts = im;
        res.valueCount = -4242;
        res.err.abs = lt::kSentinel;
        res.err.rel = lt::kSentinel;
        res.cert = XM_CERT_EXACT;
        res.minPairGap = lt::kSentinel;
        res.defectiveSuspect = 7;
        unsigned char before[sizeof(XmLinalgNonsymResult)];
        std::memcpy(before, &res, sizeof res);
        double reRef[4];
        double imRef[4];
        std::memset(reRef, 0xA5, sizeof reRef);
        std::memset(imRef, 0xA5, sizeof imRef);
        double reCopy[4];
        double imCopy[4];
        std::memcpy(reCopy, reRef, sizeof reCopy);
        std::memcpy(imCopy, imRef, sizeof imCopy);

        /* 预算 = 0 ⇒ 一步都不许走 ⇒ 必然未收敛 */
        const XmStatus st = xm::linalg::NonsymEigenImpl(&av, work, &res, 0, nullptr, nullptr);
        c.Status(st, XM_CONVERGENCE, "锚点 50：迭代预算耗尽 ⇒ XM_CONVERGENCE（不是 XM_OK）");
        c.Check(std::memcmp(before, &res, sizeof res) == 0, "锚点 50：结果结构字节级未被改动");
        c.Check(res.valueCount == -4242, "锚点 50：不写 valueCount");
        c.Check(res.err.abs == lt::kSentinel && res.err.rel == lt::kSentinel, "锚点 50：不写 err");
        c.Check(res.cert == XM_CERT_EXACT, "锚点 50：不写 cert");
        c.Check(res.minPairGap == lt::kSentinel, "锚点 50：不写 minPairGap");
        c.Check(res.defectiveSuspect == 7, "锚点 50：不写 defectiveSuspect");
        c.Check(std::memcmp(reRef, reCopy, sizeof reCopy) == 0, "锚点 50：不写实部缓冲");
        c.Check(std::memcmp(imRef, imCopy, sizeof imCopy) == 0, "锚点 50：不写虚部缓冲");

        /* 两态可区分：同一输入在正常预算下 ⇒ XM_OK + cert = BOUNDED */
        double reOk[4];
        double imOk[4];
        XmLinalgNonsymResult ok = {};
        ok.realParts = reOk;
        ok.imagParts = imOk;
        c.Status(XmLinalg_NonsymEigen(&av, work, &ok), XM_OK, "锚点 50：正常预算下同一输入分解成功");
        c.Check(ok.cert == XM_CERT_BOUNDED, "锚点 50：正常预算 ⇒ cert = XM_CERT_BOUNDED");
        c.Check(ok.valueCount == 3, "锚点 50：正常预算 ⇒ 写出 3 个特征值");
    }

    /* ── 锚点 51（补充）：**零值分支**的 `cert` 档位（03 篇 §3.1 的强制关系） ──
     * **契约**：`‖A‖_inf = 0` ⇒ `A = 0` ⇒ 全部特征值为 0 ⇒ `err = {0, 0}`
     * ⇒ 按 03 篇 §3.1「两者皆 0 表示『精确』」（`XmCert` 为 `XM_CERT_EXACT`）+
     * 「**上界为 0 的充要条件是『可判定为精确』**」⇒ `cert` **必须**是
     * `XM_CERT_EXACT`，**不能**是 `XM_CERT_BOUNDED`。
     * **为什么必须钉**：若把 `cert` 无条件写成 BOUNDED，则 `err = {0,0}` 与
     * BOUNDED 并存 ⇒ 违反 03 篇 §3.1 ⇒ 调用方按 cert 档位解读时会误判
     * 「有非零上界」⇒ 这条**零值路径**必须有断言（否则缺陷静默存在）。
     * **不能靠「把 rel 取非零」规避**：`|value| = 0` ⇒ `rel·|value| ≡ 0` ⇒ 有效
     * 上界不变 ⇒ 只能改 `cert`。 */
    {
        const int64_t n = 3;
        double a[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double re[4];
        double im[4];
        double work[16384];
        XmLinalgNonsymResult res = {};
        res.realParts = re;
        res.imagParts = im;
        c.Status(XmLinalg_NonsymEigen(&av, work, &res), XM_OK, "锚点 51：零矩阵分解成功");
        c.Check(res.valueCount == n, "锚点 51：零矩阵 ⇒ 报告 n 个特征值");
        c.Near("锚点 51：零矩阵 ⇒ 特征值实部全为 0", re[0], 0.0, 0.0,
               "精确为零（零矩阵的特征值恒为 0）");
        c.Near("锚点 51：零矩阵 ⇒ 特征值虚部全为 0", im[0], 0.0, 0.0,
               "精确为零（零矩阵的特征值恒为实）");
        c.Near("锚点 51：零矩阵 ⇒ err.abs = 0（零值分支）", res.err.abs, 0.0, 0.0,
               "精确为零（‖A‖_inf = 0 ⇒ δ = c·eps·n·‖A‖_inf = 0；D-73 ③ 的零值分支）");
        c.Near("锚点 51：零矩阵 ⇒ err.rel = 0（零值分支）", res.err.rel, 0.0, 0.0,
               "精确为零（零值分支：两者皆 0 表示『精确』；03 篇 §3.1）");
        /* ★ **逐位**判定（不用浮点 ==，也不用「容差 = 0 的近似」）：`xmt::UlpKey` 是
         *   IEEE-754 位模式的单调映射 ⇒ **序键相同 ⇔ 位模式相同** ⇒ 这里断言的是
         *   「err.abs / err.rel 的位模式**恰为 +0.0 的位模式**」⇒ 连 `-0.0` 与
         *   非规格化数都被排除。
         *   ⚠ **为什么不用 `Ulp(…, 0)`**：`UlpDistance` 对 `-0.0` 与 `+0.0` 返回 0
         *   （IEEE 认为二者数值相等）⇒ 抓不到符号位差异 ⇒ 位级判定必须用 `UlpKey`。 */
        c.Check(xmt::UlpKey(res.err.abs) == xmt::UlpKey(0.0),
                "锚点 51：零矩阵 ⇒ err.abs 的位模式恰为 +0.0（逐位判定，不用浮点 ==）");
        c.Check(xmt::UlpKey(res.err.rel) == xmt::UlpKey(0.0),
                "锚点 51：零矩阵 ⇒ err.rel 的位模式恰为 +0.0（逐位判定，不用浮点 ==）");
        c.Check(xmt::UlpKey(re[0]) == xmt::UlpKey(0.0),
                "锚点 51：零矩阵 ⇒ 特征值实部的位模式恰为 +0.0（逐位判定）");
        c.Check(xmt::UlpKey(im[0]) == xmt::UlpKey(0.0),
                "锚点 51：零矩阵 ⇒ 特征值虚部的位模式恰为 +0.0（逐位判定）");
        c.Check(res.cert == XM_CERT_EXACT,
                "锚点 51：零矩阵 ⇒ cert = XM_CERT_EXACT（上界为 0 ⇒ 必须 EXACT；03 篇 §3.1）");
        /* 对照：非零矩阵 ⇒ 仍是 BOUNDED（零值分支不得外溢） */
        double b[9] = {2.0, 1.0, 0.0, 0.0, 2.0, 1.0, 0.0, 0.0, 2.0};
        XmMatrixView bv;
        XmLinalg_MakeRowMajorView(b, n, n, &bv);
        XmLinalgNonsymResult res2 = {};
        res2.realParts = re;
        res2.imagParts = im;
        c.Status(XmLinalg_NonsymEigen(&bv, work, &res2), XM_OK, "锚点 51：非零矩阵分解成功");
        c.Check(res2.cert == XM_CERT_BOUNDED,
                "锚点 51：非零矩阵 ⇒ cert = XM_CERT_BOUNDED（零值分支不外溢）");
    }

    /* ── 锚点 52（补充）：迭代中产生 NaN / ±Inf ⇒ `XM_NUMERIC`（**按成因**分类） ──
     * **样本**：元素量级 ~1e200 的方阵 ⇒ 平衡与上 Hessenberg 化尚可，但双移位多项式
     * 的 `scale · scale` 溢出成 Inf ⇒ 迭代中产生 NaN / ±Inf（03 篇 §5.1）⇒ 入口必须
     * 报 `XM_NUMERIC`（**不是** `XM_CONVERGENCE`）⇒ 且**一个字段都不写**。
     * **为什么必须钉**：`XM_NUMERIC` 与 `XM_CONVERGENCE` 都「不写出参」⇒ 只看「没写出参」
     * **分不出是哪个成因**；而成因决定调用方怎么处置（数值失效 ⇒ 查输入量级；未收敛 ⇒
     * 换路径 / 加预算）⇒ ⇒ 必须把「哪个码」钉住。
     * **对照**：同结构但量级正常 ⇒ 必须 `XM_OK`（⇒ 判据不是「大矩阵就失败」）。 */
    {
        const int64_t n = 4;
        double a[16];
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                a[(i * n) + j] = ((i == j) ? 1.0 : 0.5) * 1.0e200;
            }
        }
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, n, n, &av);
        double work[16384];
        double re[8];
        double im[8];
        XmLinalgNonsymResult res = {};
        res.realParts = re;
        res.imagParts = im;
        res.valueCount = -31337;
        res.err.abs = lt::kSentinel;
        res.err.rel = lt::kSentinel;
        res.cert = XM_CERT_EXACT;
        res.minPairGap = lt::kSentinel;
        res.defectiveSuspect = 5;
        unsigned char before[sizeof(XmLinalgNonsymResult)];
        std::memcpy(before, &res, sizeof res);
        c.Status(XmLinalg_NonsymEigen(&av, work, &res), XM_NUMERIC,
                 "锚点 52：迭代中产生 NaN/Inf ⇒ XM_NUMERIC（不是 XM_CONVERGENCE）");
        c.Check(std::memcmp(before, &res, sizeof res) == 0,
                "锚点 52：数值失效路径不写结果结构（字节级守值）");
        c.Check(res.valueCount == -31337, "锚点 52：数值失效路径不写 valueCount");
        c.Check(res.err.abs == lt::kSentinel && res.err.rel == lt::kSentinel,
                "锚点 52：数值失效路径不写 err");
        c.Check(res.cert == XM_CERT_EXACT, "锚点 52：数值失效路径不写 cert");
        c.Check(res.defectiveSuspect == 5, "锚点 52：数值失效路径不写 defectiveSuspect");

        /* 对照：同结构、量级正常 ⇒ 必须成功（判据不是「大矩阵就失败」） */
        double b[16];
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                b[(i * n) + j] = ((i == j) ? 1.0 : 0.5);
            }
        }
        XmMatrixView bv;
        XmLinalg_MakeRowMajorView(b, n, n, &bv);
        XmLinalgNonsymResult ok = {};
        ok.realParts = re;
        ok.imagParts = im;
        c.Status(XmLinalg_NonsymEigen(&bv, work, &ok), XM_OK,
                 "锚点 52：同结构但量级正常 ⇒ 分解成功（对照）");
        c.Check(ok.valueCount == n, "锚点 52：对照样本给出 n 个特征值");
        c.Check(ok.cert == XM_CERT_BOUNDED, "锚点 52：对照样本 cert = XM_CERT_BOUNDED");
    }

    return c.Report("LinalgEigen");
}
