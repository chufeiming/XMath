/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgCholesky.cpp
 *  模块:   tests/Unit/Linalg（分解正确性）
 *  职责:   Cholesky 三形态的验收锚点 6–7、54：LLT 残差、Bunch–Kaufman 块枢轴、
 *          非对称/非正定的失败语义可区分
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **三种形态的因子布局不同，测试必须分别重建**（见 Cholesky.h）：
 *      LLT 的 L 对角线存实际的 `sqrt(枢轴)`；LDLT / Bunch–Kaufman 的 L 是
 *      **单位**下三角（对角线约定为 1、存储中不写）、D 另存。
 *
 *      **锚点 7 的"路径标志"用 `twoByTwoBlocks > 0` 判定**：这是头文件公开的
 *      块枢轴可见标志（07 篇 §4.3）。
 *
 *      **失败语义必须可区分**：非对称（不在定义域内）⇒ XM_DOMAIN；参数错 ⇒
 *      XM_BAD_PARAM。两者混用会让调用方无法区分"数据不对"与"用法不对"。
 *
 *      **锚点 54：Bunch–Kaufman 的零枢轴 ⇒ XM_SINGULAR（精确奇异）**：零主元
 *      **且无 2×2 块枢轴可兜** ⇒ 该矩阵精确奇异（det = 0）⇒ 报 `XM_SINGULAR`；
 *      **不得**报 `XM_DOMAIN`（那是「输入不在本形态的定义域内」：LLT / LDLT 的
 *      非正定与对称性校验超差）⇒ ⇒ **同一矩阵**走 LLT / LDLT 得 `XM_DOMAIN`、
 *      走 BK 得 `XM_SINGULAR`，**两个码可区分**（07 篇 §5、§6 锚点 54）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgCholesky_Run
 *  不变量: 本套件全绿 ⇒ LLT 残差在界内、LDLT/BK 满足 A = L·D·Lᵀ、BK 确实用了
 *          2×2 块枢轴、非对称与非正定的失败码可区分、精确奇异矩阵在 BK 路径上返回
 *          XM_SINGULAR（与 LLT / LDLT 的 XM_DOMAIN 可区分）且失败不写出参
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev3  ★ **新增锚点 54（D-125 裁定）**：Bunch–Kaufman 的零枢轴
 *                      ⇒ `XM_SINGULAR`（精确奇异，det = 0）的两条互补样本；
 *                      **反向断言**：同一矩阵走 LLT / LDLT ⇒ `XM_DOMAIN` ⇒ 两码
 *                      可区分；失败路径**一个出参都不写**（哨兵值位模式守值）。
 *                      ★ **只增断言**：公共面签名 / 结构体布局 / 数值行为**一字未动**
 *                      ⇒ ABI 零漂移。
 *      2026-10-25  rev2  新增「Cholesky 容量查询」的负路径与两段式衔接断言块：
 *                      a / q 为空、非方阵 ⇒ 坏参数；n = 1024 超范围 ⇒ 不支持；
 *                      失败不写出参（查询结构保持哨兵值）；q 报出的尺寸与工作区
 *                      被随后的 CholLlt 真实消费。该入口此前在 tests/ 全树**零出现**
 *                      （门禁层 1 判红）⇒ 其失败语义从未被断言钉住。
 *                      ★ **只增断言**：公共面签名 / 结构体布局 / 数值行为**一字未动**
 *                      ⇒ ABI 零漂移。
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Cholesky.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"

#include <cmath>
#include <cstdint>
#include <cstring>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 由 LLT 的 L 重建 L·Lᵀ（L 的对角线存实际值，不是 1）
void ReconstructLlt(const double* l, int64_t n, double* out)
{
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            const int64_t pmax = (i < j) ? i : j;
            double sum = 0.0;
            for (int64_t p = 0; p <= pmax; ++p) {
                sum += l[(i * n) + p] * l[(j * n) + p];
            }
            out[(i * n) + j] = sum;
        }
    }
}

/// 由 LDLT / Bunch–Kaufman 的 L（单位下三角）与 D 重建 L·D·Lᵀ
void ReconstructLdl(const double* l, const double* d, int64_t n, double* out)
{
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (int64_t p = 0; p < n; ++p) {
                const double lip = (p == i) ? 1.0 : ((p < i) ? l[(i * n) + p] : 0.0);
                if (lip == 0.0) {
                    continue;
                }
                for (int64_t q = 0; q < n; ++q) {
                    const double ljq = (q == j) ? 1.0 : ((q < j) ? l[(j * n) + q] : 0.0);
                    if (ljq == 0.0) {
                        continue;
                    }
                    sum += lip * d[(p * n) + q] * ljq;
                }
            }
            out[(i * n) + j] = sum;
        }
    }
}

/// 逐元素最大偏差
double MaxAbsDiff(const double* a, const double* b, int64_t count)
{
    double worst = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        const double d = std::fabs(a[i] - b[i]);
        if (d > worst) {
            worst = d;
        }
    }
    return worst;
}

/// 两个 double 的**位模式**是否相同（位精确判准）
/// @note **为什么不用浮点 `==`**：22 篇禁把浮点相等当逻辑判断 ⇒ 哨兵比对改走
///       位模式比较（与 Contract 套件同款口径）。
bool SameBits(double a, double b)
{
    uint64_t x = 0;
    uint64_t y = 0;
    std::memcpy(&x, &a, sizeof x);
    std::memcpy(&y, &b, sizeof y);
    return x == y;
}
} /* namespace */

int XmTest_LinalgCholesky_Run(void)
{
    xmt::Case c;
    c.Reset();

    const int64_t n = 4;
    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);

    /* ── 锚点 6：LLT 在对称正定样本上的残差 ── */
    {
        double spd[16] = {4.0, 1.0, 0.5, 0.25, 1.0, 3.0, 0.75, 0.5,
                          0.5, 0.75, 2.5, 0.5, 0.25, 0.5, 0.5, 2.0};
        double lBuf[16];
        XmMatrixView spdv;
        XmLinalg_MakeRowMajorView(spd, n, n, &spdv);
        XmMatrixView lv;
        XmLinalg_MakeRowMajorView(lBuf, n, n, &lv);
        XmLinalgCholResult res = {};
        res.l = lv;
        /* LLT 路径的 D 可为空视图 */
        double work[1024];
        const XmStatus st = XmLinalg_CholLlt(&spdv, &opts, work, &res);
        c.Status(st, XM_OK, "对称正定样本的 LLT 分解");

        double rec[16];
        ReconstructLlt(lBuf, n, rec);
        const double tol = 64.0 * XM_REAL_EPSILON * lt::NormFrob(spd, n, n);
        c.Near("锚点 6：‖A − L·Lᵀ‖_F <= 64·eps·‖A‖_F", MaxAbsDiff(spd, rec, n * n), 0.0, tol,
               "Cholesky 后向稳定界（常数取 64）");
        c.Check(res.cert == XM_CERT_BOUNDED, "锚点 6：成功路径的 cert = BOUNDED");
    }

    /* ── LDLT：A = L·D·Lᵀ（L 单位下三角） ── */
    {
        double spd[16] = {4.0, 1.0, 0.5, 0.25, 1.0, 3.0, 0.75, 0.5,
                          0.5, 0.75, 2.5, 0.5, 0.25, 0.5, 0.5, 2.0};
        double lBuf[16];
        double dBuf[16];
        XmMatrixView spdv;
        XmLinalg_MakeRowMajorView(spd, n, n, &spdv);
        XmMatrixView lv;
        XmLinalg_MakeRowMajorView(lBuf, n, n, &lv);
        XmMatrixView dv;
        XmLinalg_MakeRowMajorView(dBuf, n, n, &dv);
        XmLinalgCholResult res = {};
        res.l = lv;
        res.d = dv;
        double work[1024];
        const XmStatus st = XmLinalg_CholLdl(&spdv, &opts, work, &res);
        c.Status(st, XM_OK, "对称正定样本的 LDLT 分解");

        double rec[16];
        ReconstructLdl(lBuf, dBuf, n, rec);
        const double tol = 64.0 * XM_REAL_EPSILON * lt::NormFrob(spd, n, n);
        c.Near("LDLT：‖A − L·D·Lᵀ‖_F <= 64·eps·‖A‖_F", MaxAbsDiff(spd, rec, n * n), 0.0, tol,
               "LDLᵀ 分解的后向稳定界（常数取 64）");
    }

    /* ── 锚点 7：Bunch–Kaufman 在对称不定样本上走 2×2 块枢轴并成功返回 ── */
    {
        /* 2×2 样本：首个 1×1 主元为零 ⇒ 必须由 2×2 块兜住（否则会被误判奇异） */
        double ind2[4] = {0.0, 1.0, 1.0, 1.0};
        double l2[4];
        double d2[4];
        XmMatrixView v2;
        XmLinalg_MakeRowMajorView(ind2, 2, 2, &v2);
        XmMatrixView lv2;
        XmLinalg_MakeRowMajorView(l2, 2, 2, &lv2);
        XmMatrixView dv2;
        XmLinalg_MakeRowMajorView(d2, 2, 2, &dv2);
        XmLinalgCholResult res2 = {};
        res2.l = lv2;
        res2.d = dv2;
        double work2[1024];
        const XmStatus st2 = XmLinalg_CholBunchKaufman(&v2, &opts, work2, &res2);
        c.Status(st2, XM_OK, "对称不定 2×2 样本的 Bunch–Kaufman 分解");
        c.Check(res2.twoByTwoBlocks > 0, "锚点 7：走了 2×2 块枢轴路径（路径标志）");
        double rec2[4];
        ReconstructLdl(l2, d2, 2, rec2);
        c.Near("锚点 7：‖A − L·D·Lᵀ‖_F 在界内（2×2 块样本）", MaxAbsDiff(ind2, rec2, 4), 0.0,
               64.0 * XM_REAL_EPSILON * lt::NormFrob(ind2, 2, 2), "块 LDLᵀ 的后向稳定界（常数取 64）");
    }
    {
        /* 4×4 对称不定样本：2×2 块之后还有行 ⇒ 检验块贡献是否正确闭合 */
        double ind4[16] = {0.0, 1.0, 0.0, 0.0, 1.0, 2.0, 1.0, 0.0,
                                 0.0, 1.0, 2.0, 1.0, 0.0, 0.0, 1.0, 3.0};
        double l4[16];
        double d4[16];
        XmMatrixView v4;
        XmLinalg_MakeRowMajorView(ind4, 4, 4, &v4);
        XmMatrixView lv4;
        XmLinalg_MakeRowMajorView(l4, 4, 4, &lv4);
        XmMatrixView dv4;
        XmLinalg_MakeRowMajorView(d4, 4, 4, &dv4);
        XmLinalgCholResult res4 = {};
        res4.l = lv4;
        res4.d = dv4;
        double work4[1024];
        const XmStatus st4 = XmLinalg_CholBunchKaufman(&v4, &opts, work4, &res4);
        c.Status(st4, XM_OK, "对称不定 4×4 样本的 Bunch–Kaufman 分解");
        c.Check(res4.twoByTwoBlocks > 0, "锚点 7：4×4 样本走了 2×2 块枢轴路径");
        double rec4[16];
        ReconstructLdl(l4, d4, 4, rec4);
        c.Near("锚点 7：‖A − L·D·Lᵀ‖_F 在界内（2×2 块之后仍有行）",
               MaxAbsDiff(ind4, rec4, 16), 0.0, 64.0 * XM_REAL_EPSILON * lt::NormFrob(ind4, 4, 4),
               "块 LDLᵀ 的后向稳定界（常数取 64）");
    }

    /* ── 锚点 7：非对称 ⇒ XM_DOMAIN（不是 XM_BAD_PARAM） ── */
    {
        double asym[9] = {4.0, 1.0, 0.5, 1.2, 3.0, 0.75, 0.5, 0.9, 2.5};
        double lBuf[9];
        double dBuf[9];
        XmMatrixView av;
        XmLinalg_MakeRowMajorView(asym, 3, 3, &av);
        XmMatrixView lv;
        XmLinalg_MakeRowMajorView(lBuf, 3, 3, &lv);
        XmMatrixView dv;
        XmLinalg_MakeRowMajorView(dBuf, 3, 3, &dv);
        XmLinalgCholResult res = {};
        res.l = lv;
        res.d = dv;
        double work[1024];
        const XmStatus st = XmLinalg_CholLlt(&av, &opts, work, &res);
        c.Status(st, XM_DOMAIN, "锚点 7：非对称矩阵的 LLT 返回 XM_DOMAIN");
        c.Check(st != XM_BAD_PARAM, "锚点 7：非对称与参数错的失败码可区分");
        const XmStatus stBk = XmLinalg_CholBunchKaufman(&av, &opts, work, &res);
        c.Status(stBk, XM_DOMAIN, "锚点 7：非对称矩阵的 Bunch–Kaufman 返回 XM_DOMAIN");
    }

    /* ── 非正定（对称但不定）⇒ LLT 返回 XM_DOMAIN ── */
    {
        double neg[4] = {1.0, 2.0, 2.0, 1.0}; /* 特征值 3 与 -1 */
        double lBuf[4];
        XmMatrixView nv;
        XmLinalg_MakeRowMajorView(neg, 2, 2, &nv);
        XmMatrixView lv;
        XmLinalg_MakeRowMajorView(lBuf, 2, 2, &lv);
        XmLinalgCholResult res = {};
        res.l = lv;
        double work[1024];
        const XmStatus st = XmLinalg_CholLlt(&nv, &opts, work, &res);
        c.Status(st, XM_DOMAIN, "非正定矩阵的 LLT 返回 XM_DOMAIN（不是奇异类失败码）");
    }

    /* ── 负路径：容量查询入口（两段式第一步）的失败语义 + 两段式衔接 ──
     * **为什么必须直接断言**：Cholesky 容量查询此前在 tests/ 全树**零出现**
     * （门禁层 1 判红）⇒ 它的坏参数 / 非方阵 / 超范围三条失败语义从未被断言钉住。
     * 契约出处：Cholesky.h:66-76（@retval 清单）。 */
    {
        double spd2[16] = {4.0, 1.0, 0.5, 0.25, 1.0, 3.0, 0.75, 0.5,
                           0.5, 0.75, 2.5, 0.5, 0.25, 0.5, 0.5, 2.0};
        XmMatrixView sv;
        XmLinalg_MakeRowMajorView(spd2, n, n, &sv);
        XmLinalgQuery q = {};

        /* ⑴ q 为空 ⇒ 坏参数 */
        c.Status(XmLinalg_CholQuery(&sv, &opts, nullptr), XM_BAD_PARAM,
                 "Cholesky 容量查询：q 为空 ⇒ 坏参数");
        /* ⑵ a 为空 ⇒ 坏参数 */
        c.Status(XmLinalg_CholQuery(nullptr, &opts, &q), XM_BAD_PARAM,
                 "Cholesky 容量查询：a 为空 ⇒ 坏参数");
        /* ⑶ 非方阵 ⇒ 坏参数 */
        double rect[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        XmMatrixView rectv;
        XmLinalg_MakeRowMajorView(rect, 2, 3, &rectv);
        c.Status(XmLinalg_CholQuery(&rectv, &opts, &q), XM_BAD_PARAM,
                 "Cholesky 容量查询：非方阵 ⇒ 坏参数");
        /* ⑷ 失败不写出参（22 篇 §3.1）：查询结构保持调用方的原值 */
        XmLinalgQuery qSent = {};
        qSent.workspaceWords = -4242;
        c.Status(XmLinalg_CholQuery(&rectv, &opts, &qSent), XM_BAD_PARAM,
                 "Cholesky 容量查询：非方阵 ⇒ 坏参数（查询结构预置哨兵）");
        c.Check(qSent.workspaceWords == -4242,
                "Cholesky 容量查询：失败不写出参（查询结构保持哨兵值）");
        /* ⑸ n 超出内置覆盖范围 ⇒ 不支持 */
        double bigDummy[1] = {0.0};
        XmMatrixView bigv;
        XmLinalg_MakeRowMajorView(bigDummy, 1024, 1024, &bigv);
        c.Status(XmLinalg_CholQuery(&bigv, &opts, &q), XM_UNSUPPORTED,
                 "Cholesky 容量查询：n = 1024 超出内置覆盖范围 ⇒ 不支持");

        /* ⑹ 两段式衔接：q 报出的尺寸与工作区被随后的 CholLlt 真实消费 */
        XmLinalgQuery q2 = {};
        c.Status(XmLinalg_CholQuery(&sv, &opts, &q2), XM_OK, "Cholesky 容量查询：成功");
        c.Check(q2.factorRows == n && q2.factorCols == n, "Cholesky 容量查询：L 因子的尺寸 = n×n");
        c.Check(q2.secondRows == n && q2.secondCols == n, "Cholesky 容量查询：D 因子的尺寸 = n×n");
        double work2[52];   /* = q2.workspaceWords = 3·n² + n（n = 4） */
        c.Check(q2.workspaceWords == static_cast<int64_t>(sizeof work2 / sizeof work2[0]),
                "Cholesky 容量查询：工作区需求 = 3·n² + n（与测试缓冲的容量对齐）");
        double lBuf2[16];
        XmMatrixView lv2;
        XmLinalg_MakeRowMajorView(lBuf2, n, n, &lv2);
        XmLinalgCholResult res2 = {};
        res2.l = lv2;
        c.Status(XmLinalg_CholLlt(&sv, &opts, work2, &res2), XM_OK,
                 "Cholesky 容量查询：按 q 报出的工作区与尺寸被 CholLlt 真实消费");
    }

    /* ── 锚点 54（D-125）：Bunch–Kaufman 的零枢轴 ⇒ XM_SINGULAR（矩阵精确奇异）──
     * **契约出处**：Cholesky.h 的 `XmLinalg_CholBunchKaufman` 的 `@retval XM_SINGULAR`
     *   （「1×1 枢轴恰为 0 且无 2×2 块枢轴可兜 ⇒ 该矩阵精确奇异（det = 0）」）
     *   ＋ 07 篇 §5 失败语义表 ＋ §6 锚点 54。
     * **为什么必须直接断言**：若零枢轴被报成 `XM_DOMAIN`，调用方就无法区分
     *   「输入不在本形态的定义域内」（LLT / LDLT 的非正定、对称性校验超差）与
     *   「矩阵真的奇异」⇒ 两个码必须可区分；更糟的是报成 `XM_OK`（把奇异矩阵
     *   伪装成分解成功）。
     * **样本怎么造**（两条互补路径，各自钉住「无 2×2 块可兜」的两种成因）：
     *   ① `A = [[1,0],[0,0]]`：末位 1×1 枢轴恰为 0，**后面没有行** ⇒ 连 2×2 块的
     *      机会都没有 ⇒ 奇异。
     *   ② `A = [[0,0],[0,1]]`：首个 1×1 枢轴恰为 0 ⇒ 实现先试 2×2 块，但该块
     *      det 也为 0（**退化**）⇒ 退回 1×1 步 ⇒ 仍是零枢轴 ⇒ 奇异。
     *   （对照锚点 7 的 `[[0,1],[1,1]]`：首个枢轴也为 0，但 2×2 块 det ≠ 0 ⇒
     *     **非奇异** ⇒ `XM_OK` ⇒ 三者合起来钉住「零枢轴 ⇒ 奇异性取决于能否兜住」。）
     * **反向断言**：同一矩阵走 LLT / LDLT ⇒ `XM_DOMAIN`（非正定）⇒ 两个失败码
     *   可区分；且失败路径**一个出参都不写**（结果缓冲与结果结构保持哨兵值，
     *   位模式比对；22 篇 §3.1）。 */
    {
        /* ① 末位零枢轴：后面没有行 ⇒ 无 2×2 块可兜 ⇒ 精确奇异 */
        double sing[4] = {1.0, 0.0, 0.0, 0.0};   /* det = 0 */
        double lBuf[4];
        double dBuf[4];
        for (int64_t i = 0; i < 4; ++i) {
            lBuf[i] = lt::kSentinel;
            dBuf[i] = lt::kSentinel;
        }
        XmMatrixView sv;
        XmLinalg_MakeRowMajorView(sing, 2, 2, &sv);
        XmMatrixView lv;
        XmLinalg_MakeRowMajorView(lBuf, 2, 2, &lv);
        XmMatrixView dv;
        XmLinalg_MakeRowMajorView(dBuf, 2, 2, &dv);
        XmLinalgCholResult res = {};
        res.l = lv;
        res.d = dv;
        res.blockCount = -7;
        res.twoByTwoBlocks = -7;
        res.err.abs = lt::kSentinel;
        res.err.rel = lt::kSentinel;
        res.cert = XM_CERT_EXACT;
        double work[1024];
        const XmStatus stBk = XmLinalg_CholBunchKaufman(&sv, &opts, work, &res);
        c.Status(stBk, XM_SINGULAR,
                 "锚点 54：精确奇异矩阵的 Bunch–Kaufman 返回 XM_SINGULAR");
        c.Check(stBk != XM_OK, "锚点 54：奇异矩阵不得返回 XM_OK（不得伪装成分解成功）");
        c.Check(stBk != XM_DOMAIN,
                "锚点 54：奇异矩阵不得返回 XM_DOMAIN（与定义域错误可区分）");
        c.Check(SameBits(lBuf[0], lt::kSentinel) && SameBits(lBuf[1], lt::kSentinel) &&
                        SameBits(lBuf[2], lt::kSentinel) && SameBits(lBuf[3], lt::kSentinel),
                "锚点 54：BK 失败不写 L 因子缓冲（哨兵值位模式守值）");
        c.Check(SameBits(dBuf[0], lt::kSentinel) && SameBits(dBuf[1], lt::kSentinel) &&
                        SameBits(dBuf[2], lt::kSentinel) && SameBits(dBuf[3], lt::kSentinel),
                "锚点 54：BK 失败不写 D 因子缓冲（哨兵值位模式守值）");
        c.Check((res.blockCount == -7) && (res.twoByTwoBlocks == -7),
                "锚点 54：BK 失败不写块计数（保持调用方原值）");
        c.Check(SameBits(res.err.abs, lt::kSentinel) && SameBits(res.err.rel, lt::kSentinel),
                "锚点 54：BK 失败不写误差界（哨兵值位模式守值）");
        c.Check(res.cert == XM_CERT_EXACT,
                "锚点 54：BK 失败不写可判定性字段（保持调用方原值）");
        /* 反向断言：同一矩阵走 LLT / LDLT ⇒ XM_DOMAIN（非正定）⇒ 两个码可区分 */
        XmLinalgCholResult resLlt = {};
        resLlt.l = lv;
        resLlt.err.abs = lt::kSentinel;
        const XmStatus stLlt = XmLinalg_CholLlt(&sv, &opts, work, &resLlt);
        c.Status(stLlt, XM_DOMAIN, "锚点 54（反向）：同一奇异矩阵的 LLT 返回 XM_DOMAIN");
        XmLinalgCholResult resLdl = {};
        resLdl.l = lv;
        resLdl.d = dv;
        const XmStatus stLdl = XmLinalg_CholLdl(&sv, &opts, work, &resLdl);
        c.Status(stLdl, XM_DOMAIN, "锚点 54（反向）：同一奇异矩阵的 LDLT 返回 XM_DOMAIN");
        c.Check((stBk != stLlt) && (stBk != stLdl),
                "锚点 54（反向）：XM_SINGULAR 与 XM_DOMAIN 两个失败码可区分");
    }
    {
        /* ② 首个零枢轴：2×2 块退化（det = 0）⇒ 退回 1×1 步 ⇒ 仍为零枢轴 ⇒ 奇异 */
        double sing[4] = {0.0, 0.0, 0.0, 1.0};   /* det = 0 */
        double lBuf[4];
        double dBuf[4];
        for (int64_t i = 0; i < 4; ++i) {
            lBuf[i] = lt::kSentinel;
            dBuf[i] = lt::kSentinel;
        }
        XmMatrixView sv;
        XmLinalg_MakeRowMajorView(sing, 2, 2, &sv);
        XmMatrixView lv;
        XmLinalg_MakeRowMajorView(lBuf, 2, 2, &lv);
        XmMatrixView dv;
        XmLinalg_MakeRowMajorView(dBuf, 2, 2, &dv);
        XmLinalgCholResult res = {};
        res.l = lv;
        res.d = dv;
        res.err.abs = lt::kSentinel;
        res.err.rel = lt::kSentinel;
        double work[1024];
        const XmStatus stBk = XmLinalg_CholBunchKaufman(&sv, &opts, work, &res);
        c.Status(stBk, XM_SINGULAR,
                 "锚点 54：2×2 块退化后的零枢轴 ⇒ Bunch–Kaufman 返回 XM_SINGULAR");
        c.Check(SameBits(lBuf[0], lt::kSentinel) && SameBits(lBuf[1], lt::kSentinel) &&
                        SameBits(lBuf[2], lt::kSentinel) && SameBits(lBuf[3], lt::kSentinel),
                "锚点 54：BK 失败不写 L 因子缓冲（哨兵值位模式守值，退化样本）");
    }
    return c.Report("LinalgCholesky");
}
