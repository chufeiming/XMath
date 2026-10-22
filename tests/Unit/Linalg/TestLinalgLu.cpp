/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgLu.cpp
 *  模块:   tests/Unit/Linalg（分解正确性）
 *  职责:   LU 分解的验收锚点 1–4：黄金主元序列、残差界、增长因子上界、奇异判定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **锚点 1 的黄金样本是手算的**：矩阵刻意构造成每一步都要换行（对角线不是
 *      列最大值），手算的主元序列写死在 `kGoldenPivot` 里 ⇒ 若实现的换行次序
 *      变了，断言立刻变红，而不是"两边都错、一起变绿"。
 *
 *      **锚点 3 的口径**：增长因子 = ‖U‖_inf /(‖A‖_inf·n)，其中 ‖U‖_inf 只累加
 *      上三角（与实现的定义一致）；分母里的 ‖A‖_inf 取**原矩阵**的范数。
 *
 *      **失败不写出参**：奇异路径上分解缓冲、主元数组、误差界都必须保持调用方
 *      原值（07 篇 §5 的事务性语义）⇒ 用哨兵值观察。
 *
 *      **锚点 30/30b/31 必须跨过"多面板"这条线**：分块 LU 的尾块更新（TRSM + GEMM）
 *      只在面板数 ≥ 2 时才被执行 ⇒ 断言若只走单面板路径（n ≤ 默认块大小 64），
 *      永远碰不到尾块更新。本文件用**更小的块大小**（公共选项，合法区间
 *      [1, min(m,n)]）在 n = 64 上制造多面板（8 个面板），并另加 n = 128 的默认
 *      块大小用例（与基准读数同形）。锚点 31 是**反向断言**：真正奇异的矩阵仍
 *      必须报 `XM_SINGULAR`（防止把判据改成"永远成功"而让锚点 30 假绿）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgLu_Run
 *  不变量: 本套件全绿 ⇒ 主元序列与手算一致、残差在标准界内、增长因子是上界、
 *          近奇异矩阵被判为奇异、多面板路径上的良态矩阵分解正确
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev2  补锚点 30/30b/31：多面板路径上的良态矩阵必须 XM_OK
 *                      且残差在界内、真奇异矩阵仍报 XM_SINGULAR（覆盖分块尾块
 *                      更新的回归；修前 n > 2·块大小的分解结果错误 ⇒ 良态矩阵
 *                      被判 XM_SINGULAR）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/LU.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/Status.h"

#include <cmath>
#include <cstdint>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 黄金样本：6×6；每一步的列最大值都不在当前行 ⇒ 强制换行
const double kGolden[6][6] = {
    {1.0, 2.0, 3.0, 4.0, 5.0, 6.0},
    {2.0, 1.0, 0.0, 0.0, 0.0, 0.0},
    {0.0, 3.0, 1.0, 0.0, 0.0, 0.0},
    {0.0, 0.0, 4.0, 1.0, 0.0, 0.0},
    {0.0, 0.0, 0.0, 5.0, 1.0, 0.0},
    {0.0, 0.0, 0.0, 0.0, 6.0, 1.0},
};

/// 黄金主元序列（手算：每步选该列绝对值最大的行，必要时换行）
const int64_t kGoldenPivot[6] = {1, 2, 3, 4, 5, 5};

/// 由打包因子重建 L·U（L 为单位下三角：对角线约定为 1，存储中不写）
void ReconstructLuProduct(const double* lu, int64_t n, double* out)
{
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (int64_t k = 0; k < n; ++k) {
                double l = 0.0;
                if (k == i) {
                    l = 1.0; /* 单位对角 */
                } else if (k < i) {
                    l = lu[(i * n) + k];
                }
                const double u = (k <= j) ? lu[(k * n) + j] : 0.0;
                sum += l * u;
            }
            out[(i * n) + j] = sum;
        }
    }
}

/// 打包因子的上三角部分的无穷范数（逐行绝对值之和的最大者）
double UpperInfNorm(const double* lu, int64_t n)
{
    double best = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int64_t j = i; j < n; ++j) {
            sum += std::fabs(lu[(i * n) + j]);
        }
        if (sum > best) {
            best = sum;
        }
    }
    return best;
}

/// 残差 ‖P·A − L·U‖_inf（**测试侧独立重建** L·U ⇒ 与被测实现互为对照）
/// @param scratch 暂存缓冲（至少 n*n 个 double；用于承载 P·A）
double LuResidualInf(const double* a, int64_t n, const double* lu, const int64_t* pivot,
                      double* scratch)
{
    for (int64_t i = 0; i < n * n; ++i) {
        scratch[i] = a[i];
    }
    lt::ApplyRowSwaps(scratch, n, n, pivot, n);
    double worst = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (int64_t k = 0; k < n; ++k) {
                const double l = (k == i) ? 1.0 : ((k < i) ? lu[(i * n) + k] : 0.0);
                const double u = (k <= j) ? lu[(k * n) + j] : 0.0;
                sum += l * u;
            }
            const double d = std::fabs(scratch[(i * n) + j] - sum);
            if (d > worst) {
                worst = d;
            }
        }
    }
    return worst;
}

/// 严格对角占优的良态矩阵（对角 = 行绝对值和 + 1 ⇒ 非奇异且条件数温和）
/// @note 与基准套件（`bench/LinalgBench.cpp`）的构造同形：**良态** ⇒ 若分解报奇异
///       或残差爆掉，责任在被测实现而不是输入矩阵。
void FillWellCondioned(double* a, int64_t n, uint64_t& state)
{
    for (int64_t i = 0; i < n; ++i) {
        double rowSum = 0.0;
        for (int64_t j = 0; j < n; ++j) {
            const double v = lt::NextUniform(state, -1.0, 1.0);
            a[(i * n) + j] = v;
            rowSum += std::fabs(v);
        }
        a[(i * n) + i] = rowSum + 1.0;
    }
}

} /* namespace */

int XmTest_LinalgLu_Run(void)
{
    xmt::Case c;
    c.Reset();

    const int64_t n = 6;
    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);

    /* ── 锚点 1 + 2：黄金样本的主元序列与分解残差 ── */
    {
        double a[36];
        double pa[36];
        double luProduct[36];
        double luBuf[36];
        int64_t pivot[6];
        for (int64_t r = 0; r < n; ++r) {
            for (int64_t cc = 0; cc < n; ++cc) {
                a[(r * n) + cc] = kGolden[r][cc];
            }
        }
        XmMatrixView av;
        c.Status(XmLinalg_MakeRowMajorView(a, n, n, &av), XM_OK, "黄金样本视图构造");
        XmMatrixView luView;
        c.Status(XmLinalg_MakeRowMajorView(luBuf, n, n, &luView), XM_OK, "因子视图构造");

        XmLinalgQuery q = {};
        c.Status(XmLinalg_LuQuery(&av, &opts, &q), XM_OK, "LU 容量查询");
        c.Check(q.factorRows == n, "LU 容量查询：结果行数 = min(rows,cols)");
        c.Check(q.factorCols == n, "LU 容量查询：结果列数 = cols");
        c.Check(q.permLength == n, "LU 容量查询：主元数组长度 = min(rows,cols)");

        XmLinalgLuResult res = {};
        res.lu = luView;
        res.pivot = pivot;
        double work[1024];
        const XmStatus st = XmLinalg_LuFactor(&av, &opts, work, &res);
        c.Status(st, XM_OK, "黄金样本 LU 分解");

        /* 锚点 1：主元序列逐项相等 */
        for (int64_t j = 0; j < n; ++j) {
            c.Check(pivot[j] == kGoldenPivot[j], "锚点 1：主元序列与手算逐项相等");
        }
        c.Check(res.pivotCount == n, "锚点 1：主元个数 = min(rows,cols)");

        /* 锚点 2：残差 ‖P·A − L·U‖_inf <= 64·eps·‖A‖_inf·n */
        for (int64_t i = 0; i < n * n; ++i) {
            pa[i] = a[i];
        }
        lt::ApplyRowSwaps(pa, n, n, pivot, n);
        ReconstructLuProduct(luBuf, n, luProduct);
        double residual = 0.0;
        for (int64_t i = 0; i < n * n; ++i) {
            const double d = std::fabs(pa[i] - luProduct[i]);
            if (d > residual) {
                residual = d;
            }
        }
        const double tol = 64.0 * XM_REAL_EPSILON * lt::NormInf(a, n, n) * static_cast<double>(n);
        c.Near("锚点 2：‖P·A − L·U‖_inf <= 64·eps·‖A‖_inf·n", residual, 0.0, tol,
               "标准后向稳定界 γ_n 的保守取用（n = 6）");
    }

    /* ── 锚点 3：growthUpper 是实测增长因子的上界（1000 组随机矩阵中抽 100 组） ── */
    {
        uint64_t state = 0x5EED1234ABCDULL;
        int64_t checked = 0;
        int64_t nonSingular = 0;
        for (int64_t trial = 0; trial < 1000; ++trial) {
            const int64_t m = 8;
            double a[64];
            double luBuf[64];
            int64_t pivot[8];
            lt::FillRandom(a, m * m, state, -1.0, 1.0);
            XmMatrixView av;
            XmLinalg_MakeRowMajorView(a, m, m, &av);
            XmMatrixView luView;
            XmLinalg_MakeRowMajorView(luBuf, m, m, &luView);
            XmLinalgLuResult res = {};
            res.lu = luView;
            res.pivot = pivot;
            double work[1024];
            const XmStatus st = XmLinalg_LuFactor(&av, &opts, work, &res);
            if (st != XM_OK) {
                continue; /* 随机样本判奇异：跳过（不计入抽检） */
            }
            ++nonSingular;
            if ((trial % 10) != 0) {
                continue; /* 每 10 组抽检 1 组 ⇒ 100 组 */
            }
            ++checked;
            const double measured = UpperInfNorm(luBuf, m) / (lt::NormInf(a, m, m) * static_cast<double>(m));
            c.Check(res.growthUpper >= measured,
                    "锚点 3：growthUpper >= 实测 ‖U‖_inf/(‖A‖_inf·n)（上界而非估计）");
        }
        c.Check(checked == 100, "锚点 3：抽检样本数为 100");
        c.Check(nonSingular > 900, "锚点 3：随机样本绝大多数非奇异（抽检有意义）");
    }

    /* ── 锚点 4：diag(1, 1e-18) 不得返回 XM_OK 且 rcond > 0 ── */
    {
        double a[4] = {1.0, 0.0, 0.0, 1.0e-18};
        double luBuf[4];
        int64_t pivot[2];
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, 2, 2, &av);
        XmMatrixView luView;
        XmLinalg_MakeRowMajorView(luBuf, 2, 2, &luView);
        XmLinalgLuResult res = {};
        res.lu = luView;
        res.pivot = pivot;
        double work[1024];
        const XmStatus st = XmLinalg_LuFactor(&av, &opts, work, &res);
        c.Check(!((st == XM_OK) && (res.rcond > 0.0)),
                "锚点 4：diag(1, 1e-18) 不得返回 XM_OK 且 rcond > 0");
        c.Check((st == XM_SINGULAR) || (res.rcond == 0.0),
                "锚点 4：diag(1, 1e-18) 判奇异（失败码或 rcond = 0）");
    }

    /* ── 锚点 30：多面板路径上的良态矩阵必须分解成功（分块尾块更新的回归）──
     *
     * **为什么要有这一条**：分块 LU 的尾块更新（TRSM + GEMM）只在**面板数 ≥ 2**
     * 时才被执行，而缺陷恰好集中在尾块更新 ⇒ 断言必须**跨过"2 个面板"这条线**，
     * 否则断言永远走在没问题的路径上（层内此前的最大断言规模是 64，而默认块大小
     * 恰是 64 ⇒ 恰好只走单面板路径 ⇒ 缺陷被掩盖）。
     * 手段：固定 n、用**更小的块大小**制造多面板（块大小是公共选项，合法区间
     * [1, min(m,n)]），既覆盖多面板路径，又不必把断言规模放大到几百。 */
    {
        const int64_t nCase = 64;
        /* 块大小 8 ⇒ 8 个面板；16 ⇒ 4 个面板；64 ⇒ 1 个面板（对照组） */
        const int64_t blockSizes[3] = {8, 16, 64};
        for (int bi = 0; bi < 3; ++bi) {
            const int64_t bs = blockSizes[bi];
            XmLinalgOpts o = {};
            XmLinalg_OptsInit(&o);
            o.blockSize = bs;
            double a[64 * 64];
            double luBuf[64 * 64];
            double scratch[64 * 64];
            double work[64 * 64 + 256];
            int64_t pivot[64];
            uint64_t state = 0xA11CE5EEDULL + static_cast<uint64_t>(bs);
            FillWellCondioned(a, nCase, state);

            XmMatrixView av;
            XmLinalg_MakeRowMajorView(a, nCase, nCase, &av);
            XmMatrixView luView;
            XmLinalg_MakeRowMajorView(luBuf, nCase, nCase, &luView);
            XmLinalgQuery q = {};
            XmLinalg_QueryInit(&q);
            c.Status(XmLinalg_LuQuery(&av, &o, &q), XM_OK, "锚点 30：容量查询");
            c.Check(q.workspaceWords <= static_cast<int64_t>(sizeof(work) / sizeof(double)),
                    "锚点 30：工作区容量不超过测试缓冲");
            XmLinalgLuResult res = {};
            res.lu = luView;
            res.pivot = pivot;
            const XmStatus st = XmLinalg_LuFactor(&av, &o, work, &res);
            c.Status(st, XM_OK, "锚点 30：多面板良态矩阵必须返回 XM_OK（不得报奇异）");
            if (st == XM_OK) {
                c.Check(res.rcond > 0.0, "锚点 30：成功路径 rcond > 0");
                const double residual = LuResidualInf(a, nCase, luBuf, pivot, scratch);
                const double tol = 64.0 * XM_REAL_EPSILON * lt::NormInf(a, nCase, nCase) *
                                   static_cast<double>(nCase);
                c.Near("锚点 30：多面板残差 ‖P·A − L·U‖_inf <= 64·eps·‖A‖_inf·n", residual, 0.0,
                       tol, "标准后向稳定界 γ_n 的保守取用");
            }
        }
    }

    /* ── 锚点 30b：默认块大小下的较大规模（与基准读数同形） ── */
    {
        const int64_t nCase = 128;
        double a[128 * 128];
        double luBuf[128 * 128];
        double scratch[128 * 128];
        double work[128 * 128 + 512];
        int64_t pivot[128];
        uint64_t state = 0xB0B0DEADULL;
        FillWellCondioned(a, nCase, state);

        XmLinalgOpts o = {};
        XmLinalg_OptsInit(&o); /* 默认块大小（64）⇒ n = 128 走 2 个面板 */
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, nCase, nCase, &av);
        XmMatrixView luView;
        XmLinalg_MakeRowMajorView(luBuf, nCase, nCase, &luView);
        XmLinalgQuery q = {};
        XmLinalg_QueryInit(&q);
        c.Status(XmLinalg_LuQuery(&av, &o, &q), XM_OK, "锚点 30b：容量查询");
        c.Check(q.workspaceWords <= static_cast<int64_t>(sizeof(work) / sizeof(double)),
                "锚点 30b：工作区容量不超过测试缓冲");
        XmLinalgLuResult res = {};
        res.lu = luView;
        res.pivot = pivot;
        const XmStatus st = XmLinalg_LuFactor(&av, &o, work, &res);
        c.Status(st, XM_OK, "锚点 30b：n = 128 默认块大小必须返回 XM_OK");
        if (st == XM_OK) {
            const double residual = LuResidualInf(a, nCase, luBuf, pivot, scratch);
            const double tol =
                64.0 * XM_REAL_EPSILON * lt::NormInf(a, nCase, nCase) * static_cast<double>(nCase);
            c.Near("锚点 30b：n = 128 残差 ‖P·A − L·U‖_inf <= 64·eps·‖A‖_inf·n", residual, 0.0,
                   tol, "标准后向稳定界 γ_n 的保守取用");
        }
    }

    /* ── 锚点 31：多面板路径上真正奇异的矩阵**仍必须**报 XM_SINGULAR ──
     *
     * **反向断言**：防止把判据改成"永远成功"（那会让锚点 30 变成假绿）。
     * 构造：严格对角占优矩阵的**第 40 列整列置零** ⇒ 该列在消元中恒为零（前一
     * 面板的尾块更新对该列的贡献也是零 ⇒ 零列不会被"填回"非零值）⇒ 主元精确为零
     * ⇒ 必须判奇异。列号 40 落在**后一个面板**里（块大小 8 ⇒ 面板 k = 40）⇒
     * 顺带覆盖多面板路径上的奇异判定。 */
    {
        const int64_t nCase = 64;
        const int64_t zeroCol = 40;
        double a[64 * 64];
        double luBuf[64 * 64];
        double work[64 * 64 + 256];
        int64_t pivot[64];
        uint64_t state = 0xC0FFEEULL;
        FillWellCondioned(a, nCase, state);
        for (int64_t i = 0; i < nCase; ++i) {
            a[(i * nCase) + zeroCol] = 0.0;
        }

        XmLinalgOpts o = {};
        XmLinalg_OptsInit(&o);
        o.blockSize = 8;
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, nCase, nCase, &av);
        XmMatrixView luView;
        XmLinalg_MakeRowMajorView(luBuf, nCase, nCase, &luView);
        XmLinalgQuery q = {};
        XmLinalg_QueryInit(&q);
        c.Status(XmLinalg_LuQuery(&av, &o, &q), XM_OK, "锚点 31：容量查询");
        XmLinalgLuResult res = {};
        res.lu = luView;
        res.pivot = pivot;
        const XmStatus st = XmLinalg_LuFactor(&av, &o, work, &res);
        c.Check(st == XM_SINGULAR, "锚点 31：多面板路径上的零列矩阵必须报 XM_SINGULAR");
        c.Check(!((st == XM_OK) && (res.rcond > 0.0)),
                "锚点 31：奇异矩阵不得返回 XM_OK 且 rcond > 0");
    }

    /* ── 失败不写出参（07 篇 §5 的事务性语义） ── */
    {
        double a[4] = {1.0, 2.0, 2.0, 4.0}; /* 严格奇异：第 2 列是第 1 列的 2 倍 */
        double luBuf[4];
        int64_t pivot[2];
        for (int64_t i = 0; i < 4; ++i) {
            luBuf[i] = lt::kSentinel;
        }
        pivot[0] = -777;
        pivot[1] = -777;
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(a, 2, 2, &av);
        XmMatrixView luView;
        XmLinalg_MakeRowMajorView(luBuf, 2, 2, &luView);
        XmLinalgLuResult res = {};
        res.lu = luView;
        res.pivot = pivot;
        res.err.abs = lt::kSentinel;
        res.err.rel = lt::kSentinel;
        double work[1024];
        const XmStatus st = XmLinalg_LuFactor(&av, &opts, work, &res);
        c.Check(st != XM_OK, "失败路径：奇异矩阵不得返回 XM_OK");
        c.Check(luBuf[0] == lt::kSentinel && luBuf[3] == lt::kSentinel,
                "失败不写出参：因子缓冲保持哨兵值");
        c.Check(pivot[0] == -777 && pivot[1] == -777, "失败不写出参：主元数组保持哨兵值");
        c.Check(res.err.abs == lt::kSentinel && res.err.rel == lt::kSentinel,
                "失败不写出参：误差界保持哨兵值");
    }

    return c.Report("LinalgLu");
}
