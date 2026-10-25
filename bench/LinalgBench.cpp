/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   LinalgBench.cpp
 *  模块:   bench（基准 harness） / linalg（L3 稠密线性代数基准）
 *  职责:   B-13、B-14 的黄金基准：稠密 LU / QR / Cholesky 与 SVD
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **两段式调用纪律**：本层的分解入口是「Query（问容量）→ 调用方分配 →
 *      Factor（填结果）」⇒ 基准**必须**照这个范式做：工作区与结果缓冲在计时
 *      区间**之外**分配一次并复用（真实调用方的做法）⇒ 测到的是分解本身，
 *      不是分配器的开销。
 *
 *      **GFLOPS 的浮点模型必须写明**：18 篇 §2 的 B-13 判据是 "GFLOPS + 分解
 *      时间"，但 GFLOPS 依赖**浮点操作计数模型**，不同算法模型不同：
 *      · LU（部分主元）：`(2/3)·n³`
 *      · QR（Householder）：`(4/3)·n³`
 *      · Cholesky（LLT）：`(1/3)·n³`
 *      本文件把模型写在注释里并把 GFLOPS 作为**注释行**登记（GFLOPS 不是耗时
 *      量纲 ⇒ 不参与门禁的"回退比例"计算，时间才是可比量）。
 *
 *      **SVD 的浮点模型缺失**：本层 SVD 走**单边 Jacobi**（不是 07 篇 §4.4 的
 *      双对角化 + QR 迭代），没有公认的浮点计数模型 ⇒ **不报 GFLOPS**（不编
 *      数字）；只报耗时。另外本层 API **未暴露扫描轮数** ⇒ "迭代次数"这一判据
 *      暂缺（已登记为待裁项）。
 *
 *      **输入矩阵确定性**：按固定 seed 生成 ⇒ 同一台机器上每次跑的矩阵逐位相同
 *      ⇒ 读数可比。Cholesky 用**对称正定**矩阵（对角占优）⇒ LLT 路径必然成立。
 *------------------------------------------------------------------------------
 *  依赖:   bench/BenchHarness.h、bench/BenchSuites.h、XMath/Linalg 下的公共头（L3）
 *  导出:   xmbench::runLinalgBench
 *  不变量: ① stdout 无输出；② 无文件作用域可变状态；③ 工作区与结果缓冲在计时外分配
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（B-13、B-14 黄金基准）
 *============================================================================*/

#include "XMath/Linalg/Cholesky.h"
#include "XMath/Linalg/LU.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/QR.h"
#include "XMath/Linalg/SVD.h"

#include "BenchHarness.h"
#include "BenchSuites.h"

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace xmbench {
namespace {

/// 稠密分解的规模（18 篇 §2：B-13 = 64/128/256/512，B-14 = 64/128/256）
constexpr int64_t kB13Sizes[] = {64, 128, 256, 512};
constexpr int64_t kB14Sizes[] = {64, 128, 256};

/// 一般矩阵（行主序；带对角增强 ⇒ 非奇异）
std::vector<double> makeGeneral(int64_t n, uint64_t seed)
{
    Rng rng(seed);
    std::vector<double> a(static_cast<size_t>(n * n), 0.0);
    for (int64_t i = 0; i < n; ++i) {
        double rowSum = 0.0;
        for (int64_t j = 0; j < n; ++j) {
            const double v = rng.range(-1.0, 1.0);
            a[static_cast<size_t>((i * n) + j)] = v;
            rowSum += std::fabs(v);
        }
        a[static_cast<size_t>((i * n) + i)] = rowSum + 1.0;
    }
    return a;
}

/// 对称正定矩阵（对角占优 ⇒ SPD；LLT 路径的输入）
std::vector<double> makeSpd(int64_t n, uint64_t seed)
{
    Rng rng(seed);
    std::vector<double> a(static_cast<size_t>(n * n), 0.0);
    for (int64_t i = 0; i < n; ++i) {
        double rowSum = 0.0;
        for (int64_t j = 0; j < n; ++j) {
            if (i == j) {
                continue;
            }
            const double v = rng.range(-0.25, 0.25);
            a[static_cast<size_t>((i * n) + j)] = v;
            a[static_cast<size_t>((j * n) + i)] = v;
            rowSum += std::fabs(v);
        }
        a[static_cast<size_t>((i * n) + i)] = rowSum + 1.0;
    }
    return a;
}

/// 浮点计数模型 → GFLOPS（模型写在各 bench 的注释里）
double gflopsOf(double flops, double ns)
{
    if (ns <= 0.0) {
        return 0.0;
    }
    return flops / (ns * 1.0e-9) / 1.0e9;
}

/// 行主序视图（元素个数步距：rowStride = cols、colStride = 1）
XmMatrixView rowMajor(double* data, int64_t rows, int64_t cols)
{
    XmMatrixView v = {};
    v.data = data;
    v.rows = rows;
    v.cols = cols;
    v.rowStride = cols;
    v.colStride = 1;
    v.transposed = 0;
    return v;
}

/// 失败码文本：**L3 自有段**的码在 Core 的码表里没有登记（`XmStatus_Text` 会返回
/// "XM_UNKNOWN"）⇒ 本文件把 L3 的 `XM_SINGULAR` 显名，避免说明行读不出失败原因。
std::string linalgFailText(XmStatus st)
{
    if (st == XM_SINGULAR) {
        return "XM_SINGULAR";
    }
    return XmStatus_Text(st);
}

/// L3 的失败说明行（带失败码文本）
std::string linalgFailNote(const char* id, const char* suite, XmStatus st)
{
    return std::string(id) + " " + suite + "：分解失败（状态码 " + linalgFailText(st) +
           "）⇒ 未出读数";
}

// ── B-13 LU ─────────────────────────────────────────────────────────────────

void benchLu(Report& rep, int64_t n)
{
    std::vector<double> a = makeGeneral(n, 0x1a2b3c01ULL + static_cast<uint64_t>(n));
    XmMatrixView view = rowMajor(a.data(), n, n);

    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);
    XmLinalgQuery q = {};
    XmLinalg_QueryInit(&q);
    if (XmLinalg_LuQuery(&view, &opts, &q) != XM_OK) {
        rep.addNote("B-13 lu_" + std::to_string(n) + "：容量查询失败 ⇒ 未出读数");
        return;
    }

    const size_t workWords = static_cast<size_t>(q.workspaceWords > 0 ? q.workspaceWords : 1);
    std::vector<double> work(workWords);
    std::vector<double> fac(static_cast<size_t>(q.factorRows * q.factorCols));
    std::vector<int64_t> pivot(static_cast<size_t>(q.permLength > 0 ? q.permLength : 1));

    XmLinalgLuResult res = {};
    res.lu = rowMajor(fac.data(), q.factorRows, q.factorCols);
    res.pivot = pivot.data();

    Sink sink;
    int64_t bad = 0;
    XmStatus firstBad = XM_OK;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            const XmStatus st = XmLinalg_LuFactor(&view, &opts, work.data(), &res);
            tally(st, bad, firstBad);
            sink.add(res.lu.data[0]);
        }
    };
    const BenchReading rd = bestPerOpNs(fn);
    const double ns = rd.nsPerOp;
    if (bad != 0) {
        rep.addNote(linalgFailNote("B-13", ("lu_" + std::to_string(n)).c_str(), firstBad));
        return;
    }
    const std::string suite = "lu_" + std::to_string(n);
    rep.addTime("B-13", suite.c_str(), rd);
    const double flops = (2.0 / 3.0) * static_cast<double>(n) * static_cast<double>(n) *
                         static_cast<double>(n);
    rep.addMetric("B-13", (suite + "_gflops").c_str(), gflopsOf(flops, ns), "gflops");
}

// ── B-13 QR ─────────────────────────────────────────────────────────────────

void benchQr(Report& rep, int64_t n)
{
    std::vector<double> a = makeGeneral(n, 0x1a2b3c02ULL + static_cast<uint64_t>(n));
    XmMatrixView view = rowMajor(a.data(), n, n);

    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);
    XmLinalgQuery q = {};
    XmLinalg_QueryInit(&q);
    if (XmLinalg_QrQuery(&view, &opts, &q) != XM_OK) {
        rep.addNote("B-13 qr_" + std::to_string(n) + "：容量查询失败 ⇒ 未出读数");
        return;
    }

    const size_t workWords = static_cast<size_t>(q.workspaceWords > 0 ? q.workspaceWords : 1);
    std::vector<double> work(workWords);
    std::vector<double> qbuf(static_cast<size_t>(q.factorRows * q.factorCols));
    std::vector<double> rbuf(static_cast<size_t>(q.secondRows * q.secondCols));
    std::vector<int64_t> colpivot(static_cast<size_t>(q.permLength > 0 ? q.permLength : 1));

    XmLinalgQrResult res = {};
    res.q = rowMajor(qbuf.data(), q.factorRows, q.factorCols);
    res.r = rowMajor(rbuf.data(), q.secondRows, q.secondCols);
    res.colPivot = colpivot.data();

    Sink sink;
    int64_t bad = 0;
    XmStatus firstBad = XM_OK;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            const XmStatus st = XmLinalg_QrFactor(&view, &opts, work.data(), &res);
            tally(st, bad, firstBad);
            sink.add(res.r.data[0]);
        }
    };
    const BenchReading rd = bestPerOpNs(fn);
    const double ns = rd.nsPerOp;
    if (bad != 0) {
        rep.addNote(linalgFailNote("B-13", ("qr_" + std::to_string(n)).c_str(), firstBad));
        return;
    }
    const std::string suite = "qr_" + std::to_string(n);
    rep.addTime("B-13", suite.c_str(), rd);
    const double flops = (4.0 / 3.0) * static_cast<double>(n) * static_cast<double>(n) *
                         static_cast<double>(n);
    rep.addMetric("B-13", (suite + "_gflops").c_str(), gflopsOf(flops, ns), "gflops");
}

// ── B-13 Cholesky ───────────────────────────────────────────────────────────

void benchCholesky(Report& rep, int64_t n)
{
    std::vector<double> a = makeSpd(n, 0x1a2b3c03ULL + static_cast<uint64_t>(n));
    XmMatrixView view = rowMajor(a.data(), n, n);

    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);
    XmLinalgQuery q = {};
    XmLinalg_QueryInit(&q);
    if (XmLinalg_CholQuery(&view, &opts, &q) != XM_OK) {
        rep.addNote("B-13 chol_" + std::to_string(n) + "：容量查询失败 ⇒ 未出读数");
        return;
    }

    const size_t workWords = static_cast<size_t>(q.workspaceWords > 0 ? q.workspaceWords : 1);
    std::vector<double> work(workWords);
    std::vector<double> lbuf(static_cast<size_t>(q.factorRows * q.factorCols));
    std::vector<double> dbuf(static_cast<size_t>(q.secondRows * q.secondCols));

    XmLinalgCholResult res = {};
    res.l = rowMajor(lbuf.data(), q.factorRows, q.factorCols);
    res.d = rowMajor(dbuf.data(), q.secondRows, q.secondCols);

    Sink sink;
    int64_t bad = 0;
    XmStatus firstBad = XM_OK;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            const XmStatus st = XmLinalg_CholLlt(&view, &opts, work.data(), &res);
            tally(st, bad, firstBad);
            sink.add(res.l.data[0]);
        }
    };
    const BenchReading rd = bestPerOpNs(fn);
    const double ns = rd.nsPerOp;
    if (bad != 0) {
        rep.addNote(linalgFailNote("B-13", ("chol_" + std::to_string(n)).c_str(), firstBad));
        return;
    }
    const std::string suite = "chol_" + std::to_string(n);
    rep.addTime("B-13", suite.c_str(), rd);
    const double flops = (1.0 / 3.0) * static_cast<double>(n) * static_cast<double>(n) *
                         static_cast<double>(n);
    rep.addMetric("B-13", (suite + "_gflops").c_str(), gflopsOf(flops, ns), "gflops");
}

// ── B-14 SVD ────────────────────────────────────────────────────────────────

void benchSvd(Report& rep, int64_t n)
{
    std::vector<double> a = makeGeneral(n, 0x1a2b3c04ULL + static_cast<uint64_t>(n));
    XmMatrixView view = rowMajor(a.data(), n, n);

    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);
    XmLinalgQuery q = {};
    XmLinalg_QueryInit(&q);
    if (XmLinalg_SvdQuery(&view, &opts, &q) != XM_OK) {
        rep.addNote("B-14 svd_" + std::to_string(n) + "：容量查询失败 ⇒ 未出读数");
        return;
    }

    const size_t workWords = static_cast<size_t>(q.workspaceWords > 0 ? q.workspaceWords : 1);
    std::vector<double> work(workWords);
    std::vector<double> ubuf(static_cast<size_t>(q.factorRows * q.factorCols));
    std::vector<double> vbuf(static_cast<size_t>(q.secondRows * q.secondCols));
    std::vector<double> sv(static_cast<size_t>(q.scalarCount > 0 ? q.scalarCount : 1));

    XmLinalgSvdResult res = {};
    res.u = rowMajor(ubuf.data(), q.factorRows, q.factorCols);
    res.v = rowMajor(vbuf.data(), q.secondRows, q.secondCols);
    res.singularValues = sv.data();

    Sink sink;
    int64_t bad = 0;
    XmStatus firstBad = XM_OK;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            const XmStatus st = XmLinalg_SvdFactor(&view, &opts, work.data(), &res);
            tally(st, bad, firstBad);
            sink.add(res.singularValues[0]);
        }
    };
    const BenchReading rd = bestPerOpNs(fn);
    if (bad != 0) {
        rep.addNote(linalgFailNote("B-14", ("svd_" + std::to_string(n)).c_str(), firstBad));
        return;
    }
    rep.addTime("B-14", ("svd_" + std::to_string(n)).c_str(), rd);
}

}  // namespace

void runLinalgBench(Report& rep)
{
    for (const int64_t n : kB13Sizes) {
        benchLu(rep, n);
        benchQr(rep, n);
        benchCholesky(rep, n);
    }
    for (const int64_t n : kB14Sizes) {
        benchSvd(rep, n);
    }
}

}  // namespace xmbench
