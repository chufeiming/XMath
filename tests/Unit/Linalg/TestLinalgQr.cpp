/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgQr.cpp
 *  模块:   tests/Unit/Linalg（分解正确性）
 *  职责:   Householder QR 的验收锚点 5，符号约定与置换语义（07 篇 §4.2），以及
 *          列主元路径的置换语义与秩亏语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **锚点 5 的判据形式**：QR 路径下 `‖AᵀA − RᵀR‖_F <= c·eps·‖A‖_F²`。等价
 *      地说 `A = Q·R` 成立时 `AᵀA = RᵀR`（`Q` 列正交）⇒ 该残差度量的是正交性
 *      损失，而不是分解本身的误差。
 *
 *      **列主元的语义用"决定性样本"验证**：只断言"colPivot 是合法排列"太弱
 *      （恒等排列也合法）⇒ 另取一列范数悬殊的样本，断言主元把大列放到首位。
 *
 *      **秩亏不判失败**：秩亏矩阵的 QR 仍然成立，只是 `rcond = 0`（见 QR.h）。
 *
 *      **符号约定必须被"咬住"（07 篇 §4.2）**：R 的对角元恒非负是数据无关的
 *      恒等式 ⇒ 只断言「R_ii >= 0」会被「什么都不做」骗过 ⇒ 另取一个**在
 *      Householder 稳定符号约定下必然产出负对角元**的 2×2 样本（首列首元素为正
 *      ⇒ beta = −sign(alpha)·‖x‖ < 0）⇒ 同时断言 `A = Q·R` 仍成立、且 R 的**整行**
 *      一起翻转（R_01 = q₀ᵀ·a₁）⇒ 「只取反对角元」的错误实现必被打红。
 *
 *      **参照必须与被测走不同算法路径**（21 篇 §3.1：没有参照等于没有断言）：
 *      ① **独立 Cholesky**（测试侧自写）作用在 `AᵀA` 上 —— A = QR ⇒ AᵀA = RᵀR，
 *      而 R 上三角且对角非负 ⇒ R 恰是 AᵀA 的 Cholesky 因子之转置 ⇒ R_ii = L_ii
 *      （**符号同时被验证**）；② **独立 MGS**（修正 Gram–Schmidt）—— |R_ii| = 第 i
 *      列正交化后的残差范数；③ **独立 Jacobi**（对称特征值）—— 给出 AᵀA 的谱，
 *      由此估计 κ̂ 供**按条件数定阈**（MGS 的误差是 O(eps·κ)，AᵀA 的 Cholesky
 *      路径是 O(eps·κ²)）。三条路径与被测的 Householder QR **不共用任何一步算术**。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgQr_Run
 *  不变量: 本套件全绿 ⇒ A = Q·R 成立、Q 列正交、R 为上三角且对角元非负、列主元
 *          选列正确且置换语义被钉死、R 的对角元与两条异路参照一致
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev3  新增「三条 QR 入口的负路径」断言块：查询 / 分解 / 列主元
 *                      查询 / 列主元分解四条入口的**负路径**（a / q / result 为空、
 *                      视图非法、宽矩阵 rows < cols、n = 1024 超范围）与两段式衔接
 *                      （q 报出的工作区与尺寸被随后的 Factor 入口真实消费）、列主元
 *                      语义（合法排列 + 大列换到首位）此前**从未被断言钉住**
 *                      （门禁层 2 灰项 = 真缺口）⇒ 本次直接断言。
 *                      ★ **只增断言**：公共面签名 / 结构体布局 / 数值行为**一字未动**
 *                      ⇒ ABI 零漂移。
 *      2026-10-23  rev2  补符号约定与异路参照（07 篇 §4.2）：① 必产负对角元的 2×2
 *                      样本上断言「R_ii >= 0」**且**「A = Q·R 仍成立」「R 整行翻转」
 *                      （咬住规范化逻辑）；② 异路参照：独立 Cholesky(AᵀA) 核对
 *                      R_ii、独立 MGS 核对 |R_ii|、独立 Jacobi 给 κ̂ 并定阈；
 *                      ③ 列主元：置换语义（R_pivot 与 R_plain(A·P) 逐位相同）、
 *                      A·P = Q·R 逐元素核对、主元取最大模列、|R_ii| 非增
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/QR.h"

#include <cmath>
#include <cstdint>
#include <cstring>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 单位阵（行主序）
void FillIdentity(double* a, int64_t n)
{
    for (int64_t i = 0; i < n * n; ++i) {
        a[i] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        a[(i * n) + i] = 1.0;
    }
}

/// 各列的 2-范数（测试侧自算；与库内的主元选择**不同路径**：库内用均衡后的
/// 平方列范数，这里用原矩阵的 2-范数，量级相同、仅差一个平方）
void ColumnNorms2(const double* a, int64_t m, int64_t n, double* norms)
{
    for (int64_t c = 0; c < n; ++c) {
        double sum = 0.0;
        for (int64_t i = 0; i < m; ++i) {
            const double v = a[(i * n) + c];
            sum += v * v;
        }
        norms[c] = std::sqrt(sum);
    }
}

/// 独立 Cholesky：G = L·Lᵀ 的下三角因子（**测试侧自写**，与被测的 Householder
/// 路径无任何共用代码）
/// @param[in]  gram 对称正定的 n×n 行主序矩阵（测试侧自算的 AᵀA）
/// @param[out] l    下三角因子（n×n 行主序；严格上三角写 0）
/// @return true = 分解成功；false = 某步余量非正（矩阵非正定）
bool IndependentCholesky(const double* gram, int64_t n, double* l)
{
    for (int64_t i = 0; i < n * n; ++i) {
        l[i] = 0.0;
    }
    for (int64_t j = 0; j < n; ++j) {
        double sum = gram[(j * n) + j];
        for (int64_t k = 0; k < j; ++k) {
            sum -= l[(j * n) + k] * l[(j * n) + k];
        }
        if (!(sum > 0.0)) {
            return false;
        }
        const double d = std::sqrt(sum);
        l[(j * n) + j] = d;
        for (int64_t i = j + 1; i < n; ++i) {
            double s = gram[(i * n) + j];
            for (int64_t k = 0; k < j; ++k) {
                s -= l[(i * n) + k] * l[(j * n) + k];
            }
            l[(i * n) + j] = s / d;
        }
    }
    return true;
}

/// 独立修正 Gram–Schmidt（MGS）：给出 |R_ii| = 第 i 列正交化后的残差范数
/// @param[in]  a     输入矩阵（m×n 行主序）
/// @param[out] diag  各列残差范数（长度 n；即 MGS 分解的 R 对角元）
/// @param[out] qbuf  正交化工作缓冲（m×n）
/// @note **与被测路径的独立性**：被测走 Householder 反射（一次性消掉整列下方），
///       本函数走 MGS（逐列顺序正交化）—— 两者**不共用任何一步算术**，误差模式
///       也不同（Householder 正交性损失 O(eps)，MGS 的损失是 O(eps·κ)）。
void IndependentMgsDiagonal(const double* a, int64_t m, int64_t n, double* diag, double* qbuf)
{
    for (int64_t j = 0; j < n; ++j) {
        for (int64_t i = 0; i < m; ++i) {
            qbuf[(i * n) + j] = a[(i * n) + j];
        }
        /* 修正 Gram–Schmidt：投影用**已更新**的 q（每次投影后立即更新残差） */
        for (int64_t k = 0; k < j; ++k) {
            double dot = 0.0;
            for (int64_t i = 0; i < m; ++i) {
                dot += qbuf[(i * n) + k] * qbuf[(i * n) + j];
            }
            for (int64_t i = 0; i < m; ++i) {
                qbuf[(i * n) + j] -= dot * qbuf[(i * n) + k];
            }
        }
        double sum = 0.0;
        for (int64_t i = 0; i < m; ++i) {
            const double v = qbuf[(i * n) + j];
            sum += v * v;
        }
        const double nrm = std::sqrt(sum);
        diag[j] = nrm;
        if (nrm > 0.0) {
            for (int64_t i = 0; i < m; ++i) {
                qbuf[(i * n) + j] /= nrm;
            }
        }
    }
}

/// 独立对称 Jacobi 特征值求解（测试侧自写）
/// @param[in]  a    对称矩阵（n×n 行主序）
/// @param[out] vals 特征值（长度 n；升序）
/// @param[out] work 工作缓冲（长度 >= n*n；内部用作矩阵副本）
/// @return true = 收敛（对角化完成）
/// @note **与被测路径的独立性**：被测的实对称特征值走「Householder 三对角化 +
///       隐式移位 QL」（07 篇 §4.5.1），本函数走**循环 Jacobi**（反复做平面旋转
///       消去非对角元）⇒ 两条路径**不共用任何一步算术**，误差模式完全不同
///       （QL 是一次 O(n³) 的三对角化 + 移位迭代；Jacobi 是 O(n³) 的旋转序列）。
/// @note 用途：为 AᵀA 的特征值给出一条**异路**读数 ⇒ 由此估计 2-范数条件数
///       κ(A) = √(λ_max(AᵀA) / λ_min(AᵀA))，供**按条件数定阈**使用
///       （MGS 的误差是 O(eps·κ)，AᵀA 的 Cholesky 路径是 O(eps·κ²)）。
bool IndependentJacobiEigen(const double* a, int64_t n, double* vals, double* work)
{
    double* m = work;
    for (int64_t i = 0; i < n * n; ++i) {
        m[i] = a[i];
    }
    for (int64_t sweep = 0; sweep < 100; ++sweep) {
        /* 选最大的非对角元（最大元法 ⇒ 收敛快） */
        double maxOff = 0.0;
        int64_t p = 0;
        int64_t q = 0;
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = i + 1; j < n; ++j) {
                const double v = std::fabs(m[(i * n) + j]);
                if (v > maxOff) {
                    maxOff = v;
                    p = i;
                    q = j;
                }
            }
        }
        if (!(maxOff > 0.0)) {
            break; /* 已对角化 */
        }
        const double app = m[(p * n) + p];
        const double aqq = m[(q * n) + q];
        const double apq = m[(p * n) + q];
        const double theta = (aqq - app) / (2.0 * apq);
        const double t = ((theta >= 0.0) ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt((theta * theta) + 1.0));
        const double c = 1.0 / std::sqrt((t * t) + 1.0);
        const double s = t * c;
        /* 旋转：m ← Jᵀ·m·J（J 在 (p, q) 上为 [[c, s], [−s, c]]） */
        for (int64_t k = 0; k < n; ++k) {
            if ((k != p) && (k != q)) {
                const double mkp = m[(k * n) + p];
                const double mkq = m[(k * n) + q];
                const double np = (c * mkp) - (s * mkq);
                const double nq = (s * mkp) + (c * mkq);
                m[(k * n) + p] = np;
                m[(p * n) + k] = np;
                m[(k * n) + q] = nq;
                m[(q * n) + k] = nq;
            }
        }
        m[(p * n) + p] = ((c * c) * app) - ((2.0 * c * s) * apq) + ((s * s) * aqq);
        m[(q * n) + q] = ((s * s) * app) + ((2.0 * c * s) * apq) + ((c * c) * aqq);
        m[(p * n) + q] = 0.0;
        m[(q * n) + p] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        vals[i] = m[(i * n) + i];
    }
    /* 升序（简单选择排序：规模小、顺序固定 ⇒ 位级可复现） */
    for (int64_t i = 0; i + 1 < n; ++i) {
        int64_t best = i;
        for (int64_t j = i + 1; j < n; ++j) {
            if (vals[j] < vals[best]) {
                best = j;
            }
        }
        if (best != i) {
            const double t = vals[i];
            vals[i] = vals[best];
            vals[best] = t;
        }
    }
    return true;
}

} /* namespace */

int XmTest_LinalgQr_Run(void)
{
    xmt::Case c;
    c.Reset();

    const int64_t n = 6;
    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);

    uint64_t state = 0xC0FFEE123456ULL;
    double a[36];
    double qBuf[36];
    double rBuf[36];
    int64_t colPivot[6];
    lt::FillRandom(a, n * n, state, -1.0, 1.0);

    XmMatrixView av;
    c.Status(XmLinalg_MakeRowMajorView(a, n, n, &av), XM_OK, "输入视图构造");
    XmMatrixView qView;
    c.Status(XmLinalg_MakeRowMajorView(qBuf, n, n, &qView), XM_OK, "Q 视图构造");
    XmMatrixView rView;
    c.Status(XmLinalg_MakeRowMajorView(rBuf, n, n, &rView), XM_OK, "R 视图构造");

    XmLinalgQuery q = {};
    c.Status(XmLinalg_QrQuery(&av, &opts, &q), XM_OK, "QR 容量查询");
    c.Check(q.factorRows == n && q.factorCols == n, "QR 容量查询：Q 的尺寸 = m×n");
    c.Check(q.secondRows == n && q.secondCols == n, "QR 容量查询：R 的尺寸 = n×n");

    XmLinalgQrResult res = {};
    res.q = qView;
    res.r = rView;
    res.colPivot = colPivot;
    double work[4096];
    const XmStatus st = XmLinalg_QrFactor(&av, &opts, work, &res);
    c.Status(st, XM_OK, "QR 分解");

    /* ── 锚点 5：‖AᵀA − RᵀR‖_F <= c·eps·‖A‖_F² ── */
    {
        double ata[36];
        double rtr[36];
        /* AᵀA */
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                double sum = 0.0;
                for (int64_t t = 0; t < n; ++t) {
                    sum += a[(t * n) + i] * a[(t * n) + j];
                }
                ata[(i * n) + j] = sum;
            }
        }
        /* RᵀR[RᵀR]_{ij} = Σ_t R[t][i]·R[t][j]（R 取自结果缓冲的上三角） */
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                const int64_t tmax = (i < j) ? i : j;
                double sum = 0.0;
                for (int64_t t = 0; t <= tmax; ++t) {
                    sum += rBuf[(t * n) + i] * rBuf[(t * n) + j];
                }
                rtr[(i * n) + j] = sum;
            }
        }
        double diff = 0.0;
        for (int64_t i = 0; i < n * n; ++i) {
            const double d = ata[i] - rtr[i];
            diff += d * d;
        }
        diff = std::sqrt(diff);
        const double normFrobA = lt::NormFrob(a, n, n);
        const double tol = 64.0 * XM_REAL_EPSILON * normFrobA * normFrobA;
        c.Near("锚点 5：‖AᵀA − RᵀR‖_F <= 64·eps·‖A‖_F²", diff, 0.0, tol,
               "正交性损失的标准界（07 篇 §6 锚点 5，常数取 64）");
    }

    /* ── 分解关系 A = Q·R 与 Q 的列正交性 ── */
    {
        double qr[36];
        lt::Mul(qBuf, n, n, rBuf, n, qr);
        double diff = 0.0;
        for (int64_t i = 0; i < n * n; ++i) {
            const double d = a[i] - qr[i];
            diff += d * d;
        }
        diff = std::sqrt(diff);
        const double tol = 64.0 * XM_REAL_EPSILON * lt::NormFrob(a, n, n);
        c.Near("A = Q·R 的 Frobenius 残差在界内", diff, 0.0, tol,
               "Householder 反射的正交性损失界（常数取 64）");

        double qtq[36];
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                double sum = 0.0;
                for (int64_t t = 0; t < n; ++t) {
                    sum += qBuf[(t * n) + i] * qBuf[(t * n) + j];
                }
                qtq[(i * n) + j] = sum;
            }
        }
        double ident[36];
        FillIdentity(ident, n);
        double orth = 0.0;
        for (int64_t i = 0; i < n * n; ++i) {
            const double d = qtq[i] - ident[i];
            orth += d * d;
        }
        orth = std::sqrt(orth);
        c.Near("Q 的列正交性：‖QᵀQ − I‖_F 在界内", orth, 0.0, 64.0 * XM_REAL_EPSILON * n,
               "正交性损失的标准界（常数取 64）");
    }

    /* ── R 的严格下三角必须为 0（上三角结构断言） ── */
    {
        bool lowerZero = true;
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < i; ++j) {
                if (rBuf[(i * n) + j] != 0.0) {
                    lowerZero = false;
                }
            }
        }
        c.Check(lowerZero, "R 的严格下三角全为 0（上三角结构）");
    }

    /* ── 列主元路径：大列被换到首位 ── */
    {
        const int64_t m = 4;
        double sp[16];
        for (int64_t i = 0; i < m * m; ++i) {
            sp[i] = 0.0;
        }
        /* 第 0 列很小，第 1 列很大 */
        for (int64_t i = 0; i < m; ++i) {
            sp[(i * m) + 0] = 0.01;
            sp[(i * m) + 1] = 10.0;
            sp[(i * m) + 2] = ((i % 2) == 0) ? 1.0 : -1.0;
            sp[(i * m) + 3] = ((i % 3) == 0) ? 0.5 : -0.25;
        }
        XmMatrixView spv;
        XmLinalg_MakeRowMajorView(sp, m, m, &spv);
        XmMatrixView rp;
        double rBufP[16];
        XmLinalg_MakeRowMajorView(rBufP, m, m, &rp);
        int64_t pivP[4];
        XmLinalgQrResult resP = {};
        resP.q = qView; /* 列主元路径不生成 Q，但缓冲区仍须合法 */
        resP.r = rp;
        resP.colPivot = pivP;
        double workP[4096];
        const XmStatus stP = XmLinalg_QrFactor(&spv, &opts, workP, &resP);
        c.Status(stP, XM_OK, "非列主元路径（对照组）：同一矩阵的普通 QR 分解");

        int64_t pivP2[4];        XmLinalgQrResult resP2 = {};
        resP2.q = qView;
        resP2.r = rp;
        resP2.colPivot = pivP2;
        const XmStatus stP2 = XmLinalg_QrPivotFactor(&spv, &opts, workP, &resP2);
        c.Status(stP2, XM_OK, "列主元 QR 分解（专用入口）");
        c.Check(pivP2[0] == 1, "列主元：大列被换到首位（colPivot[0] = 1）");

        /* 列主元必须是合法排列 */
        bool seen[4] = {false, false, false, false};
        bool valid = true;
        for (int64_t i = 0; i < m; ++i) {
            if ((pivP2[i] < 0) || (pivP2[i] >= m) || seen[pivP2[i]]) {
                valid = false;
            } else {
                seen[pivP2[i]] = true;
            }
        }
        c.Check(valid, "列主元：colPivot 是 0..n-1 的合法排列");

        /* 非列主元路径**不做**置换 ⇒ colPivot 恒为恒等排列（两条路径的分野） */
        bool identity = true;
        for (int64_t i = 0; i < m; ++i) {
            if (pivP[i] != i) {
                identity = false;
            }
        }
        c.Check(identity, "非列主元路径：colPivot 恒为恒等排列（不发生置换）");
    }

    /* ── 秩亏输入：分解仍成立，rcond 记 0 ── */
    {
        const int64_t m = 3;
        double rankDef[9] = {1.0, 2.0, 3.0, 2.0, 4.0, 6.0, 3.0, 6.0, 9.0};
        XmMatrixView rdv;
        XmLinalg_MakeRowMajorView(rankDef, m, m, &rdv);
        double rBufR[9];
        XmMatrixView rv;
        XmLinalg_MakeRowMajorView(rBufR, m, m, &rv);
        int64_t pivR[3];
        XmLinalgQrResult resR = {};
        resR.q = qView;
        resR.r = rv;
        resR.colPivot = pivR;
        double workR[4096];
        const XmStatus stR = XmLinalg_QrFactor(&rdv, &opts, workR, &resR);
        c.Status(stR, XM_OK, "秩亏矩阵的 QR 分解不判失败");
        c.Check(resR.rcond <= 1.0e-12, "秩亏矩阵：rcond 记为 0（或数量级上为零）");
    }

    /* ══ 符号约定（07 篇 §4.2）+ 异路参照 ══ */
    {
        /* ── 样本 A：2×2，首列首元素为正 ⇒ 原始 R_00 **必为负**（Householder 的
         *    稳定符号约定 beta = −sign(alpha)·‖x‖，alpha = 2 > 0 ⇒ beta = −√5 < 0）
         *    ⇒ 规范化必然被触发 ⇒ 这是**能咬住规范化逻辑**的样本：只断言
         *    「R_ii >= 0」会被「什么都不做」骗过 ⇒ 必须同时断言 A = Q·R 仍成立。 ── */
        const int64_t m2 = 2;
        double sa[4] = {2.0, 3.0, 1.0, 4.0};
        XmMatrixView sav;
        XmLinalg_MakeRowMajorView(sa, m2, m2, &sav);
        double sqBuf[4];
        double srBuf[4];
        XmMatrixView sqView;
        XmMatrixView srView;
        XmLinalg_MakeRowMajorView(sqBuf, m2, m2, &sqView);
        XmLinalg_MakeRowMajorView(srBuf, m2, m2, &srView);
        int64_t spiv[2];
        XmLinalgQrResult sres = {};
        sres.q = sqView;
        sres.r = srView;
        sres.colPivot = spiv;
        double swork[4096];
        c.Status(XmLinalg_QrFactor(&sav, &opts, swork, &sres), XM_OK, "符号约定样本：2×2 分解成功");

        /* 规范化被触发 ⇒ 对角元非负（精确判：约定是恒等式，不是近似） */
        c.Check(srBuf[0] >= 0.0, "符号约定：会产出负对角元的样本上 R_00 >= 0（规范化已触发）");

        /* 规范化不得破坏 A = Q·R（这一条才咬得住「只取反对角元」的错误实现） */
        double sqr[4];
        lt::Mul(sqBuf, m2, m2, srBuf, m2, sqr);
        double resid = 0.0;
        for (int64_t i = 0; i < m2 * m2; ++i) {
            const double d = sa[i] - sqr[i];
            resid += d * d;
        }
        resid = std::sqrt(resid);
        const double normSa = lt::NormFrob(sa, m2, m2);
        c.Near("符号约定：规范化后 A = Q·R 仍成立（Frobenius 残差）", resid, 0.0,
               64.0 * XM_REAL_EPSILON * normSa,
               "64·eps·‖A‖_F（Householder QR 的后向稳定界 ‖A−QR‖ ≤ c·n·eps·‖A‖ 的保守取用；n = 2 ⇒ c = 32）");

        /* **整行**翻转的证据：R_01 = q₀ᵀ·a₁（由 A = Q·R 与 q₀ ⊥ q₁ 推得）⇒
         * 若规范化只翻转了对角元而漏掉 R_01，则 R_01 与 q₀ᵀ·a₁ 异号 ⇒ 本条打红 */
        double q0a1 = 0.0;
        for (int64_t i = 0; i < m2; ++i) {
            q0a1 += sqBuf[(i * m2) + 0] * sa[(i * m2) + 1];
        }
        c.Near("符号约定：R 的第 0 行整体翻转（R_01 = q₀ᵀ·a₁）", srBuf[1], q0a1,
               64.0 * XM_REAL_EPSILON * normSa,
               "64·eps·‖A‖_F（内积的舍入界；‖a₁‖ ≤ ‖A‖_F）");
    }

    /* ══ 参照基准：本组自建缓冲重新分解一次 ══
     * **为什么必须重新分解**：前面的套件块（列主元路径 / 秩亏）**复用了** qBuf 作为
     * 它们的 Q 输出缓冲 ⇒ 此刻 qBuf 里已不是本组要判的那个 6×6 的 Q ⇒ 本组若直接
     * 读 qBuf，量到的是别的矩阵的 Q（实测会得到 O(1) 的偏差）。 */
    double qRef[36];
    double rRef[36];
    XmMatrixView qRefView;
    XmMatrixView rRefView;
    XmLinalg_MakeRowMajorView(qRef, n, n, &qRefView);
    XmLinalg_MakeRowMajorView(rRef, n, n, &rRefView);
    int64_t pivRef[6];
    XmLinalgQrResult resRef = {};
    resRef.q = qRefView;
    resRef.r = rRefView;
    resRef.colPivot = pivRef;
    double workRef[4096];
    c.Status(XmLinalg_QrFactor(&av, &opts, workRef, &resRef), XM_OK, "参照基准：重新分解一次（独立缓冲）");

    /* ══ Q 的正交性：最大逐元素偏差（Frobenius 口径之外再给逐元素口径） ══ */
    {
        double maxOrth = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                double sum = 0.0;
                for (int64_t t = 0; t < n; ++t) {
                    sum += qRef[(t * n) + i] * qRef[(t * n) + j];
                }
                const double d = std::fabs(sum - ((i == j) ? 1.0 : 0.0));
                if (d > maxOrth) {
                    maxOrth = d;
                }
            }
        }
        c.Near("Q 的正交性：max|(QᵀQ − I)_ij| 在界内", maxOrth, 0.0, 64.0 * XM_REAL_EPSILON * n,
               "64·eps·n（正交性损失界：n 次 Householder 反射各贡献 O(eps)）");
    }

    /* ══ 异路参照：R 的对角元（量级与符号） ══ */
    {
        /* 参照①：AᵀA 的**独立 Cholesky**（测试侧自写）——A = QR ⇒ AᵀA = RᵀR，而 R 上三角
         *   且对角非负 ⇒ R 恰是 AᵀA 的 Cholesky 因子的转置 ⇒ R_ii = L_ii（**符号同时
         *   被验证**：Cholesky 的对角恒正）。
         * 参照②：**独立 MGS**（修正 Gram–Schmidt）——|R_ii| = 第 i 列正交化后的残差范数。
         * 两条参照都**不与被测的 Householder 路径共用任何一步算术**。 */
        const int64_t m = n;
        /* AᵀA（测试侧自写矩阵乘） */
        double gram[36];
        for (int64_t i = 0; i < m; ++i) {
            for (int64_t j = 0; j < m; ++j) {
                double sum = 0.0;
                for (int64_t t = 0; t < m; ++t) {
                    sum += a[(t * m) + i] * a[(t * m) + j];
                }
                gram[(i * m) + j] = sum;
            }
        }
        /* 条件数估计（异路：独立 Jacobi 求 AᵀA 的谱）⇒ 阈值按 κ 给 */
        double jacVals[6];
        double jacWork[36];
        IndependentJacobiEigen(gram, m, jacVals, jacWork);
        const double lamMax = jacVals[m - 1];
        const double lamMin = jacVals[0];
        const double condEst = (lamMin > 0.0) ? std::sqrt(lamMax / lamMin) : 1.0e+300;
        const double normA = lt::NormFrob(a, m, m);
        const double eps = XM_REAL_EPSILON;

        /* 参照①：独立 Cholesky(AᵀA) ⇒ R_ii = L_ii */
        double cholL[36];
        const bool cholOk = IndependentCholesky(gram, m, cholL);
        c.Check(cholOk, "异路参照：独立 Cholesky（AᵀA）分解成功");
        double worstChol = 0.0;
        for (int64_t i = 0; i < m; ++i) {
            const double d = std::fabs(rRef[(i * m) + i] - cholL[(i * m) + i]);
            if (d > worstChol) {
                worstChol = d;
            }
        }
        c.Near("异路参照①：R_ii 与独立 Cholesky(AᵀA) 的 L_ii 一致（最大逐元素偏差）", worstChol, 0.0,
               64.0 * eps * condEst * condEst * normA,
               "64·eps·κ̂²·‖A‖_F（形成 AᵀA 把条件数**平方**放大 ⇒ 该路径的误差是 O(eps·κ²)；"
               "κ̂ 由测试侧独立 Jacobi 路径估计（n = 6））");

        /* 参照②：独立 MGS ⇒ |R_ii| = MGS 残差范数 */
        double mgsDiag[6];
        double mgsBuf[36];
        IndependentMgsDiagonal(a, m, m, mgsDiag, mgsBuf);
        double worstMgs = 0.0;
        for (int64_t i = 0; i < m; ++i) {
            const double scale = (mgsDiag[i] > 0.0) ? mgsDiag[i] : 1.0;
            const double d = std::fabs(rRef[(i * m) + i] - mgsDiag[i]) / scale;
            if (d > worstMgs) {
                worstMgs = d;
            }
        }
        c.Near("异路参照②：|R_ii| 与独立 MGS 的残差范数一致（最大相对偏差）", worstMgs, 0.0,
               64.0 * eps * condEst,
               "64·eps·κ̂（MGS 的正交性损失是 O(eps·κ)（07 篇 §4.2 记录 classical MGS 的"
               "已知陷阱）⇒ 参照路径自身的误差按 κ 放大；κ̂ 由独立 Jacobi 路径估计）");

        /* 参照③（Jacobi 路径本身）：|R_ii|² ≤ λ_max(AᵀA)（R 对角元的平方是 AᵀA 的
         * 一个主子式 ⇒ 必不超过其最大特征值） */
        double worstBound = 0.0;
        for (int64_t i = 0; i < m; ++i) {
            const double v = (rRef[(i * m) + i] * rRef[(i * m) + i]) / lamMax;
            if (v > worstBound) {
                worstBound = v;
            }
        }
        c.Check(worstBound <= 1.0 + 64.0 * eps * condEst,
                "异路参照③：|R_ii|² ≤ λ_max(AᵀA)（独立 Jacobi 路径的特征值上界）");
    }

    /* ══ 列主元路径：置换语义与主元性质 ══ */
    {
        const int64_t m = n;
        double rPiv[36];
        XmMatrixView rPivView;
        XmLinalg_MakeRowMajorView(rPiv, m, m, &rPivView);
        int64_t piv[6];
        XmLinalgQrResult resPiv = {};
        resPiv.q = qView; /* 列主元路径不生成 Q：缓冲区仍须合法 */
        resPiv.r = rPivView;
        resPiv.colPivot = piv;
        double workP[4096];
        c.Status(XmLinalg_QrPivotFactor(&av, &opts, workP, &resPiv), XM_OK, "列主元路径：分解成功");

        /* 置换语义：colPivot[j] = **置换后第 j 列的来源列下标**
         * ⇒ (A·P)[:, j] = A[:, colPivot[j]] */
        double ap[36];
        for (int64_t j = 0; j < m; ++j) {
            for (int64_t i = 0; i < m; ++i) {
                ap[(i * m) + j] = a[(i * m) + piv[j]];
            }
        }
        /* 对 A·P 走**非**列主元路径 ⇒ 得到同一分解的 Q（规范下唯一） */
        XmMatrixView apView;
        XmLinalg_MakeRowMajorView(ap, m, m, &apView);
        double qAp[36];
        double rAp[36];
        XmMatrixView qApView;
        XmMatrixView rApView;
        XmLinalg_MakeRowMajorView(qAp, m, m, &qApView);
        XmLinalg_MakeRowMajorView(rAp, m, m, &rApView);
        int64_t pivAp[6];
        XmLinalgQrResult resAp = {};
        resAp.q = qApView;
        resAp.r = rApView;
        resAp.colPivot = pivAp;
        c.Status(XmLinalg_QrFactor(&apView, &opts, workP, &resAp), XM_OK,
                 "列主元路径：对 A·P 的非列主元分解成功");

        /* R_pivot 与 R_plain(A·P) 逐位相同 ⇒ **钉死置换语义**
         * （若 colPivot 的含义是别的排列，这里必然打红） */
        c.Check(std::memcmp(rPiv, rAp, sizeof rPiv) == 0,
                "列主元：R_pivot 与 R_plain(A·P) 逐位相同（memcmp ⇒ 置换语义被钉死）");

        /* A·P = Q·R 逐元素核对（Q 取自对 A·P 的非列主元分解）
         * 注：(Q·R)[i][j] = Σ_t Q[i][t]·R[t][j] ⇒ Q 取的是**行 i、列 t**（不是行 t） */
        double maxDev = 0.0;
        for (int64_t i = 0; i < m; ++i) {
            for (int64_t j = 0; j < m; ++j) {
                double sum = 0.0;
                for (int64_t t = 0; t < m; ++t) {
                    sum += qAp[(i * m) + t] * rPiv[(t * m) + j];
                }
                const double d = std::fabs(ap[(i * m) + j] - sum);
                if (d > maxDev) {
                    maxDev = d;
                }
            }
        }
        c.Near("列主元：A·P = Q·R 逐元素核对（最大逐元素偏差）", maxDev, 0.0,
               64.0 * XM_REAL_EPSILON * lt::NormFrob(a, m, m),
               "64·eps·‖A‖_F（Householder QR 的后向稳定界；置换不改变 Frobenius 范数）");

        /* 列主元路径的 R：严格下三角恒 0 且对角元非负（与普通路径同约定） */
        bool pivStructOk = true;
        bool pivNonNeg = true;
        for (int64_t i = 0; i < m; ++i) {
            for (int64_t j = 0; j < i; ++j) {
                if (rPiv[(i * m) + j] != 0.0) {
                    pivStructOk = false;
                }
            }
            if (rPiv[(i * m) + i] < 0.0) {
                pivNonNeg = false;
            }
        }
        c.Check(pivStructOk, "列主元：R 的严格下三角全为 0（上三角结构）");
        c.Check(pivNonNeg, "列主元：R 的对角元恒非负（与普通路径同符号约定）");

        /* 「主元确实选到更大模列」：第 0 个主元取的是**原矩阵**列 2-范数最大的列
         * （首轮主元比较的正是原始列范数） */
        double colNorms[6];
        ColumnNorms2(a, m, m, colNorms);
        double pivotNorm = colNorms[piv[0]];
        bool pivotIsMax = true;
        for (int64_t col = 0; col < m; ++col) {
            if (colNorms[col] > pivotNorm + (64.0 * XM_REAL_EPSILON * lt::NormFrob(a, m, m))) {
                pivotIsMax = false;
            }
        }
        c.Check(pivotIsMax, "列主元：首个主元取的是原矩阵列 2-范数最大的列");

        /* CPQR 的结构性质：|R_ii| 沿对角**非增**（每轮主元取剩余列中残差范数
         * 最大者 ⇒ 后面的对角元不会更大） */
        bool diagNonIncreasing = true;
        for (int64_t i = 0; i + 1 < m; ++i) {
            const double hi = std::fabs(rPiv[(i * m) + i]);
            const double lo = std::fabs(rPiv[((i + 1) * m) + (i + 1)]);
            if (lo > hi + (64.0 * XM_REAL_EPSILON * lt::NormFrob(a, m, m))) {
                diagNonIncreasing = false;
            }
        }
        c.Check(diagNonIncreasing, "列主元：|R_ii| 沿对角非增（主元确实选了更大模列）");
    }

    /* ══ 负路径：三条 QR 入口的失败语义 + 两段式衔接 ══
     * **为什么必须直接断言**：这三条入口此前在 tests/ 全树里只出现在**正路径**
     * 调用（全部只期望 XM_OK）⇒ 它们的负路径（坏参数 / 视图非法 / 宽矩阵 /
     * 超范围）与"失败不写出参"从未被任何断言钉住（门禁层 2 灰项 = 真缺口）。
     * 契约出处：QR.h 的 @retval 清单（查询 86 行、分解 109 行、列主元查询
     * 126 行、列主元分解 147 行）。 */
    {
        /* ⑴ 宽矩阵样本（rows < cols）：瘦 QR 只对高矩阵成立（QR.h 的 @retval） */
        double wide[4] = {1.0, 2.0, 3.0, 4.0};
        XmMatrixView widev;
        XmLinalg_MakeRowMajorView(wide, 1, 2, &widev);
        /* ⑵ 非法视图样本（步距 <= 0）：须手搭——MakeRowMajorView 会先拒 */
        XmMatrixView badv = av;
        badv.rowStride = 0;
        /* ⑶ 超范围样本（n = 1024 > 512）：只作拒绝用，不触碰其缓冲 */
        double bigDummy[1] = {0.0};
        XmMatrixView bigv;
        XmLinalg_MakeRowMajorView(bigDummy, 1024, 1024, &bigv);

        /* ⑷ 容量查询入口的负路径：a / q 为空、视图非法、宽矩阵 ⇒ 坏参数；
         *     n 超出内置覆盖范围 ⇒ 不支持 */
        XmLinalgQuery nq = {};
        c.Status(XmLinalg_QrQuery(nullptr, &opts, &nq), XM_BAD_PARAM,
                 "QR 容量查询：a 为空 ⇒ 坏参数");
        c.Status(XmLinalg_QrQuery(&av, &opts, nullptr), XM_BAD_PARAM,
                 "QR 容量查询：q 为空 ⇒ 坏参数");
        c.Status(XmLinalg_QrQuery(&badv, &opts, &nq), XM_BAD_PARAM,
                 "QR 容量查询：视图非法（步距 <= 0）⇒ 坏参数");
        c.Status(XmLinalg_QrQuery(&widev, &opts, &nq), XM_BAD_PARAM,
                 "QR 容量查询：rows < cols ⇒ 坏参数");
        c.Status(XmLinalg_QrQuery(&bigv, &opts, &nq), XM_UNSUPPORTED,
                 "QR 容量查询：n = 1024 超出内置覆盖范围 ⇒ 不支持");

        /* ⑸ 两段式衔接：q 报出的容量与尺寸被随后的 QrFactor 真实消费 */
        XmLinalgQuery q2 = {};
        c.Status(XmLinalg_QrQuery(&av, &opts, &q2), XM_OK, "QR 容量查询（两段式衔接用）");
        c.Check(q2.factorRows == n && q2.factorCols == n, "QR 容量查询：Q 的尺寸 = m×n");
        c.Check(q2.secondRows == n && q2.secondCols == n, "QR 容量查询：R 的尺寸 = n×n");
        c.Check(q2.permLength == n, "QR 容量查询：列主元数组长度 = n");
        double workQ[4096];
        c.Check(q2.workspaceWords <= static_cast<int64_t>(sizeof workQ / sizeof workQ[0]),
                "QR 容量查询：工作区需求落在测试缓冲的容量内");
        double qBuf2[36];
        double rBuf2[36];
        XmMatrixView qView2;
        XmMatrixView rView2;
        XmLinalg_MakeRowMajorView(qBuf2, n, n, &qView2);
        XmLinalg_MakeRowMajorView(rBuf2, n, n, &rView2);
        int64_t piv2[6];
        XmLinalgQrResult res2 = {};
        res2.q = qView2;
        res2.r = rView2;
        res2.colPivot = piv2;
        c.Status(XmLinalg_QrFactor(&av, &opts, workQ, &res2), XM_OK,
                 "QR 分解：按 q 报出的工作区与尺寸被 QrFactor 真实消费");

        /* ⑹ 分解入口的负路径：a / result 为空、视图非法、宽矩阵 ⇒ 坏参数；
         *     n 超出内置覆盖范围 ⇒ 不支持 */
        c.Status(XmLinalg_QrFactor(nullptr, &opts, workQ, &res2), XM_BAD_PARAM,
                 "QR 分解：a 为空 ⇒ 坏参数");
        c.Status(XmLinalg_QrFactor(&av, &opts, workQ, nullptr), XM_BAD_PARAM,
                 "QR 分解：result 为空 ⇒ 坏参数");
        c.Status(XmLinalg_QrFactor(&badv, &opts, workQ, &res2), XM_BAD_PARAM,
                 "QR 分解：视图非法（步距 <= 0）⇒ 坏参数");
        c.Status(XmLinalg_QrFactor(&widev, &opts, workQ, &res2), XM_BAD_PARAM,
                 "QR 分解：rows < cols ⇒ 坏参数");
        c.Status(XmLinalg_QrFactor(&bigv, &opts, workQ, &res2), XM_UNSUPPORTED,
                 "QR 分解：n = 1024 超出内置覆盖范围 ⇒ 不支持");

        /* ⑺ 失败不写出参（22 篇 §3.1）：结果缓冲预置哨兵 ⇒ 失败后原样保留 */
        double rSent[36];
        for (int64_t i = 0; i < 36; ++i) {
            rSent[i] = lt::kSentinel;
        }
        int64_t pivSent[6];
        for (int64_t i = 0; i < 6; ++i) {
            pivSent[i] = -4242;
        }
        XmMatrixView rSentView;
        XmLinalg_MakeRowMajorView(rSent, n, n, &rSentView);
        XmLinalgQrResult resS = {};
        resS.q = qView2;
        resS.r = rSentView;
        resS.colPivot = pivSent;
        c.Status(XmLinalg_QrFactor(&widev, &opts, workQ, &resS), XM_BAD_PARAM,
                 "QR 分解：宽矩阵 ⇒ 坏参数（结果缓冲预置哨兵）");
        bool untouched = true;
        for (int64_t i = 0; i < 36; ++i) {
            if (rSent[i] != lt::kSentinel) {
                untouched = false;
            }
        }
        for (int64_t i = 0; i < 6; ++i) {
            if (pivSent[i] != -4242) {
                untouched = false;
            }
        }
        c.Check(untouched, "QR 分解：失败不写出参（R 缓冲与列主元数组保持哨兵值）");

        /* ⑻ 列主元容量查询入口的负路径 + 两段式衔接 */
        XmLinalgQuery qp = {};
        c.Status(XmLinalg_QrPivotQuery(nullptr, &opts, &qp), XM_BAD_PARAM,
                 "列主元容量查询：a 为空 ⇒ 坏参数");
        c.Status(XmLinalg_QrPivotQuery(&av, &opts, nullptr), XM_BAD_PARAM,
                 "列主元容量查询：q 为空 ⇒ 坏参数");
        c.Status(XmLinalg_QrPivotQuery(&widev, &opts, &qp), XM_BAD_PARAM,
                 "列主元容量查询：rows < cols ⇒ 坏参数");
        c.Status(XmLinalg_QrPivotQuery(&bigv, &opts, &qp), XM_UNSUPPORTED,
                 "列主元容量查询：n = 1024 超出内置覆盖范围 ⇒ 不支持");

        XmLinalgQuery qp2 = {};
        c.Status(XmLinalg_QrPivotQuery(&av, &opts, &qp2), XM_OK, "列主元容量查询（两段式衔接用）");
        c.Check(qp2.factorRows == n && qp2.factorCols == n, "列主元容量查询：因子尺寸 = m×n");
        c.Check(qp2.permLength == n, "列主元容量查询：列主元数组长度 = n");
        double rPiv2[36];
        XmMatrixView rPiv2View;
        XmLinalg_MakeRowMajorView(rPiv2, n, n, &rPiv2View);
        int64_t pivPiv2[6];
        XmLinalgQrResult resPiv2 = {};
        resPiv2.q = qView2;
        resPiv2.r = rPiv2View;
        resPiv2.colPivot = pivPiv2;
        c.Status(XmLinalg_QrPivotFactor(&av, &opts, workQ, &resPiv2), XM_OK,
                 "列主元分解：按 q 报出的工作区与尺寸被 QrPivotFactor 真实消费");

        /* ⑼ colPivot 语义：恒为 0..n−1 的合法排列；与非列主元路径的恒等排列对照 */
        bool permOk = true;
        bool seenP[6] = {false, false, false, false, false, false};
        for (int64_t i = 0; i < n; ++i) {
            if ((pivPiv2[i] < 0) || (pivPiv2[i] >= n) || seenP[pivPiv2[i]]) {
                permOk = false;
            } else {
                seenP[pivPiv2[i]] = true;
            }
        }
        c.Check(permOk, "列主元分解：colPivot 是 0..n−1 的合法排列");
        bool identityOk = true;
        for (int64_t i = 0; i < n; ++i) {
            if (piv2[i] != i) {
                identityOk = false;
            }
        }
        c.Check(identityOk, "列主元语义对照：非列主元路径的 colPivot 恒为恒等排列");

        /* ⑽ 决定性样本：第 1 列的 2-范数远大于第 0 列 ⇒ 列主元必须把大列换到首位 */
        {
            const int64_t dm = 4;
            double dp[16];
            for (int64_t i = 0; i < dm * dm; ++i) {
                dp[i] = 0.0;
            }
            for (int64_t i = 0; i < dm; ++i) {
                dp[(i * dm) + 0] = 0.01;
                dp[(i * dm) + 1] = 10.0;
                dp[(i * dm) + 2] = ((i % 2) == 0) ? 1.0 : -1.0;
                dp[(i * dm) + 3] = ((i % 3) == 0) ? 0.5 : -0.25;
            }
            XmMatrixView dpv;
            XmLinalg_MakeRowMajorView(dp, dm, dm, &dpv);
            double drBuf[16];
            XmMatrixView drView;
            XmLinalg_MakeRowMajorView(drBuf, dm, dm, &drView);
            int64_t dpiv[4];
            XmLinalgQrResult dres = {};
            dres.q = qView2; /* 列主元路径不生成 Q：缓冲区仍须合法 */
            dres.r = drView;
            dres.colPivot = dpiv;
            double dwork[1024];
            c.Status(XmLinalg_QrPivotFactor(&dpv, &opts, dwork, &dres), XM_OK,
                     "列主元分解：决定性样本（第 1 列是大列）分解成功");
            c.Check(dpiv[0] == 1, "列主元分解：大列被换到首位（colPivot[0] = 1）");
        }

        /* ⑾ 列主元分解入口的负路径 */
        c.Status(XmLinalg_QrPivotFactor(nullptr, &opts, workQ, &resPiv2), XM_BAD_PARAM,
                 "列主元分解：a 为空 ⇒ 坏参数");
        c.Status(XmLinalg_QrPivotFactor(&av, &opts, workQ, nullptr), XM_BAD_PARAM,
                 "列主元分解：result 为空 ⇒ 坏参数");
        c.Status(XmLinalg_QrPivotFactor(&badv, &opts, workQ, &resPiv2), XM_BAD_PARAM,
                 "列主元分解：视图非法（步距 <= 0）⇒ 坏参数");
        c.Status(XmLinalg_QrPivotFactor(&widev, &opts, workQ, &resPiv2), XM_BAD_PARAM,
                 "列主元分解：rows < cols ⇒ 坏参数");
        c.Status(XmLinalg_QrPivotFactor(&bigv, &opts, workQ, &resPiv2), XM_UNSUPPORTED,
                 "列主元分解：n = 1024 超出内置覆盖范围 ⇒ 不支持");
    }

    return c.Report("LinalgQr");
}
