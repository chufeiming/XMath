/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSparseContract.cpp
 *  模块:   tests/Unit/Sparse（L4 稀疏与图）/ contract（契约与结构纪律）
 *  职责:   失败不写出参的逐条哨兵检查、求解器四类失败语义与两段式一致性、
 *          结构纪律（公共头零后端名、层内零稠密转接）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 "失败不写出参"必须逐条可判定**：22 篇 §3.1 要求失败路径保持调用方
 *      原值。本套件把每个出参**预置成哨兵**，失败后逐字段比对 ⇒ 契约不是"看代码
 *      觉得对"，而是随 ctest 一起跑的断言。**唯一例外是 XM_OVERFLOW**：它必须写
 *      需求数（两段式）⇒ 单独断言，且断言"只写需求数、不碰目标"。
 *
 *      **R2 假后端用"行为即函数指针"，不用全局可变状态**：vtable 没有用户数据
 *      槽位，若用全局变量记录"后端被调用了几次"就引入了静态全局可变状态
 *      （22 篇 §5 禁）⇒ 改为每个行为一个独立函数，并用"后端若被调用必然会留下的
 *      痕迹"（例如解向量的取值）来判别它到底有没有被调用 —— 判据是**可观察的
 *      副作用**，不是计数器。
 *
 *      **R3 残差对账是异路的**：期望值由本套件**自己的稠密数组**算出，被测是
 *      库内 CSR 遍历 + 无穷范数；取值全取整数 ⇒ 期望值精确可表示 ⇒ 用 ULP
 *      距离 0 断言（逐位相等），不靠"差不多相等"的容差。
 *
 *      **R4 结构纪律搬进测试**：08 篇 §6 锚点 24–26 本质是"对目录做关键字扫描"
 *      ⇒ 随 ctest 一起执行，不依赖"记得跑门禁"。扫描**全文**（含注释与字符串）
 *      —— 公共头里连"提一句后端名"都不行 ⇒ 后端清单只留在 08 篇 §4.8。
 *
 *      **R5 「失败不写出参」的运行时断言锚靠"注入分配器"而不是"看代码"**：22 篇
 *      §3.1 要求失败路径保持调用方原值 ⇒ 只做静态推理不够（本次修补的正是
 *      "失败路径已改写调用方出参"这一类**静态可推理、静态漏掉**的缺陷）。
 *      Core 的公共面**本就有**分配器注入点（`XmMem_SetAllocator`）⇒ 本套件注入
 *      「任何分配都失败」的分配器 ⇒ 图族那条**必然**走竞技场分配的入口
 *      ⇒ 返回 `XM_OOM` ⇒ 出参**逐字节**比对 ⇒ 失败路径"没写"成为**可判定**的。
 *      ⇒ **不新增任何注入设施**（复用 Core 已有的公共注入点，与 L1 的
 *      `TestNumberTheoryAllocFailure` 同一手法）；⚠ 分配器是**进程级**写 ⇒
 *      用 RAII 守卫**无条件还原**（失败路径也不留脏状态）；⚠ 输入图必须在
 *      **默认分配器**下建好（注入后连构图都会失败）。
 *
 *      **R6 Ask 族用"极大维度"而不是"注入分配器"**：三个 `Ask` 入口的失败路径是
 *      「目标侧字节数估算的乘积溢出」⇒ 需要 `> INT64_MAX/8` 量级的维度；而该维度
 *      是**纯 `int64_t` 参数** ⇒ **零内存开销**即可构造（空 COO / 空带 / 无已存块
 *      三种结构都不分配矩阵数据）⇒ 失败路径**廉价可达**、**无需任何注入设施**。
 *      ⚠ 与 R5 的分工：R5 管"分配失败"这条路径（要注入），R6 管"维度溢出"这条
 *      路径（**不要**注入——注入会让入口在更早的分配点就失败，反而测不到本条）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/{Mem,Precision,Status}.h、
 *          XMath/Sparse/{Formats,Graph,Ordering,Path,Solver,Status}.h
 *  导出:   XmTest_SparseContract_Run
 *  不变量: ① 失败路径不写任何出参（XM_OVERFLOW 写需求数除外）；② 求解器四类
 *          失败语义映射到本层段码且两两可区分；③ 公共头与层内源码零后端命中；
 *          ④ 注入的分配器**必被还原**（RAII 守卫无条件还原）；⑤ 三个 `Ask` 入口
 *          的失败路径上两个需求数出参**逐字节保持哨兵**
 *  线程:   单线程（测试工具；`XmMem_SetAllocator` 是进程级写 ⇒ 不得并行）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev4  新增 **Ask 族失败契约**断言组（`XmSparse_AssembleAsk` /
 *                      `XmSparse_BandToCsrAsk` / `XmSparse_BsrToCsrAsk`）：用**触发
 *                      乘积溢出的最小维度**（`INT64_MAX/8` ⇒ `(rows+1)*8 = INT64_MAX+1`，
 *                      纯 `int64_t` 参数 ⇒ 零内存开销）触发字节数估算溢出 ⇒ 断言
 *                      `XM_BAD_PARAM` 且两个需求数出参**逐字节保持哨兵**（22 篇 §3.1）；
 *                      每条附**阴性对照**（正常输入 ⇒ 成功且出参写齐）⇒ 证明写路径
 *                      本身是通的。
 *      2026-10-24  rev2  最短路族两条入口加 `XmErrBound* err` 出参（**必填**）：
 *                      失败路径断言"误差界出参逐字节未变"；新增"err 为空 ⇒ 坏参数"
 *      2026-10-25  rev3  新增**分配失败**断言（`XmSparse_GraphDegrees`）：注入
 *                      「任何分配都失败」的分配器（复用 Core 的 `XmMem_SetAllocator`
 *                      公共注入点，**未新增任何注入设施**）⇒ 断言 `XM_OOM` 且出度 /
 *                      总度出参**逐字节未被改动**；还原分配器后断言**行为复原**
 *                      （证明失败确由分配造成，而非入口恒返回 `XM_OOM`）
 *      2026-10-21  rev1  初版（W4-L4-01：L4 稀疏与图层第一批 —— 契约套件）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"
#include "XMath/Sparse/Graph.h"
#include "XMath/Sparse/Ordering.h"
#include "XMath/Sparse/Path.h"
#include "XMath/Sparse/Solver.h"
#include "XMath/Sparse/Status.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#ifndef XM_TEST_SOURCE_ROOT
#error "XM_TEST_SOURCE_ROOT 未定义：结构纪律断言需要源码根目录（由 tests/CMakeLists.txt 注入）"
#endif

namespace {

namespace fs = std::filesystem;

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 哨兵整数
constexpr int64_t kSentinelI64 = -777777;

// ───────────────────────────────────────────────────────────────────────────
// 假后端（行为即函数指针 ⇒ 无静态全局可变状态）
// ───────────────────────────────────────────────────────────────────────────

/// 假后端：能力查询（支持该结构）
XmStatus MockQuerySupported(const XmSparseProblem* p, XmSparseSolverQuery* q)
{
    (void)p;
    if (q == nullptr) {
        return XM_BAD_PARAM;
    }
    q->supported      = 1;
    q->estimatedNnz  = 4;
    q->estimatedBytes = 256;
    return XM_OK;
}

/// 假后端：能力查询（不支持该结构）
XmStatus MockQueryUnsupported(const XmSparseProblem* p, XmSparseSolverQuery* q)
{
    (void)p;
    if (q == nullptr) {
        return XM_BAD_PARAM;
    }
    q->supported      = 0;
    q->estimatedNnz  = 0;
    q->estimatedBytes = 0;
    return XM_OK;
}

/// 假后端：求解成功，但**谎报残差**（锚点 23 的被测条件）
/// @note 解取成右端项本身（确定性 ⇒ 测试可独立复算残差）。
XmStatus MockSolveOkLyingResidual(const XmSparseProblem* p, const XmSparseSolverOpts* o, double* x,
                                   XmSparseSolveReport* r)
{
    (void)o;
    if ((p == nullptr) || (p->matrix == nullptr) || (p->rhs == nullptr) || (x == nullptr) ||
        (r == nullptr)) {
        return XM_BAD_PARAM;
    }
    for (int64_t i = 0; i < p->matrix->rows; ++i) {
        x[i] = p->rhs[i];
    }
    r->status       = XM_SOLVE_OK;
    r->iterations   = 1;
    r->residualNorm = 12345.0;   // **谎报**：本层必须覆写为实测值
    r->rcond        = 1.0;
    r->fillActual   = 4;
    return XM_OK;
}

/// 假后端：奇异（**只写 status**，其余诊断量与解一律不写）
/// @note 于是"失败后解与报告未被写入"的断言是可判定的：那些字段只能由本层写。
XmStatus MockSolveSingular(const XmSparseProblem* p, const XmSparseSolverOpts* o, double* x,
                            XmSparseSolveReport* r)
{
    (void)p;
    (void)o;
    (void)x;
    if (r == nullptr) {
        return XM_BAD_PARAM;
    }
    r->status = XM_SOLVE_SINGULAR;
    return XM_OK;
}

/// 假后端：填充超限（写自己的诊断量，供锚点 20 从报告读出）
XmStatus MockSolveFillLimit(const XmSparseProblem* p, const XmSparseSolverOpts* o, double* x,
                             XmSparseSolveReport* r)
{
    (void)p;
    (void)o;
    (void)x;
    if (r == nullptr) {
        return XM_BAD_PARAM;
    }
    r->status     = XM_SOLVE_FILL_LIMIT;
    r->fillActual = 99;
    r->fillLimit  = 42;
    return XM_OK;
}

/// 假后端：未收敛
XmStatus MockSolveNotConverged(const XmSparseProblem* p, const XmSparseSolverOpts* o, double* x,
                                XmSparseSolveReport* r)
{
    (void)p;
    (void)o;
    (void)x;
    if (r == nullptr) {
        return XM_BAD_PARAM;
    }
    r->status = XM_SOLVE_NOT_CONVERGED;
    return XM_OK;
}

// ───────────────────────────────────────────────────────────────────────────
// 小工具
// ───────────────────────────────────────────────────────────────────────────

/// 造一个 2×2 的方阵（带值）：A = [[1,2],[3,4]]
XmStatus MakeSquare(XmSparseMatrix* out)
{
    XmStatus st = XmSparse_MatrixAlloc(out, XM_SPARSE_CSR, 2, 2, 4, XM_INDEX_I64);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmSparse_MatrixAllocValues(out, 4);
    if (!XM_SUCCEEDED(st)) {
        XmSparse_MatrixFree(out);
        return st;
    }
    int64_t* rp = static_cast<int64_t*>(out->rowPtr.data);
    rp[0]       = 0;
    rp[1]       = 2;
    rp[2]       = 4;
    int64_t* ci = static_cast<int64_t*>(out->colIdx.data);
    ci[0]       = 0;
    ci[1]       = 1;
    ci[2]       = 0;
    ci[3]       = 1;
    out->values[0] = 1.0;
    out->values[1] = 2.0;
    out->values[2] = 3.0;
    out->values[3] = 4.0;
    out->nnz        = 4;
    out->sorted     = 1;
    return XM_OK;
}

/// 造一个小图（供契约用例）
XmStatus MakeGraph(int64_t nodes, const std::vector<int64_t>& from, const std::vector<int64_t>& to,
                   const std::vector<double>& w, int directed, XmGraph* g)
{
    XmGraphBuildOpts opts = {};
    opts.structSize       = sizeof(XmGraphBuildOpts);
    opts.nodeCount        = nodes;
    opts.edgeCount        = static_cast<int64_t>(from.size());
    opts.directed         = static_cast<uint8_t>(directed);
    opts.weighted         = (w.empty()) ? static_cast<uint8_t>(0) : static_cast<uint8_t>(1);
    return XmSparse_GraphBuild(&opts, from.data(), to.data(), w.empty() ? nullptr : w.data(), g);
}

/// 用**字节哨兵**覆盖枚举的存储
/// @note 不能用"另一个合法枚举值"当哨兵：那样"失败时写了另一个合法值"也会通过
///       ⇒ 断言成了空断言。字节哨兵与任何合法值都不相等。
template <typename E>
void FillSentinel(E* e)
{
    unsigned char buf[sizeof(E)];
    std::memset(buf, 0x5A, sizeof buf);
    std::memcpy(e, buf, sizeof buf);
}

/// 枚举是否仍保持字节哨兵（未被写入）
template <typename E>
bool IsSentinel(const E& e)
{
    unsigned char buf[sizeof(E)];
    std::memset(buf, 0x5A, sizeof buf);
    return std::memcmp(&e, buf, sizeof buf) == 0;
}

// ───────────────────────────────────────────────────────────────────────────
// 存储族的失败契约
// ───────────────────────────────────────────────────────────────────────────

/// 存储族：每个公共入口的失败路径都不写任何出参；XM_OVERFLOW 写需求数
void RunStorageContract(xmt::Case& c)
{
    // XmSparse_IndexTypeFor
    {
        XmIndexType type = XM_INDEX_I32;
        FillSentinel(&type);
        c.Status(XmSparse_IndexTypeFor(-1, 1, 1, &type), XM_BAD_PARAM, "IndexTypeFor 负维度判坏参数");
        c.Check(IsSentinel(type), "IndexTypeFor 失败时不写宽度出参");
    }

    // XmSparse_IndexArrayAlloc
    {
        XmIndexArray arr = {};
        arr.data         = reinterpret_cast<void*>(static_cast<uintptr_t>(0x1234));
        arr.indexType    = XM_INDEX_I32;
        arr.count        = 4242;
        arr.owned        = 1;
        c.Status(XmSparse_IndexArrayAlloc(&arr, -1, XM_INDEX_I32), XM_BAD_PARAM,
                 "IndexArrayAlloc 负元素个数判坏参数");
        c.Check(arr.count == 4242 && arr.owned == 1 && arr.data != nullptr,
                "IndexArrayAlloc 失败时不写出参（保持调用方原值）");
    }

    // XmSparse_ConvertIndex：容量不足 ⇒ 坏参数且目标不被部分写入
    {
        XmIndexArray src = {};
        src.indexType    = XM_INDEX_I64;
        src.count        = 4;
        src.owned        = 0;
        int64_t* sbuf    = nullptr;
        c.Status(XmMem_Alloc(sizeof(int64_t) * 4, reinterpret_cast<void**>(&sbuf)), XM_OK,
                 "源索引缓冲分配成功");
        for (int64_t i = 0; i < 4; ++i) {
            sbuf[i] = i;
        }
        src.data = sbuf;

        XmIndexArray dst = {};
        c.Status(XmSparse_IndexArrayAlloc(&dst, 2, XM_INDEX_I32), XM_OK, "目标索引数组分配成功");
        int32_t* dbuf = static_cast<int32_t*>(dst.data);
        for (int64_t i = 0; i < 2; ++i) {
            dbuf[i] = -4321;
        }
        c.Status(XmSparse_ConvertIndex(&src, &dst, XM_INDEX_I32), XM_BAD_PARAM,
                 "ConvertIndex 目标容量不足判坏参数");
        c.Check(dbuf[0] == -4321 && dbuf[1] == -4321, "ConvertIndex 失败时不写目标数组");
        XmSparse_IndexArrayFree(&dst);
        XmMem_Free(sbuf);
    }

    // XmSparse_MatrixAlloc：COO / BAND / BSR 三条失败路径都不写出参
    {
        XmSparseMatrix m = {};
        m.structSize = sizeof(XmSparseMatrix);
        m.kind       = XM_SPARSE_CSR;
        m.rows       = 7;
        m.cols       = 9;
        m.nnz        = 11;
        c.Status(XmSparse_MatrixAlloc(&m, XM_SPARSE_COO, 1, 1, 1, XM_INDEX_I32), XM_BAD_PARAM,
                 "MatrixAlloc 对 COO 判坏参数");
        c.Check(m.rows == 7 && m.cols == 9 && m.nnz == 11 && m.rowPtr.data == nullptr,
                "MatrixAlloc 失败时不写出参");
        c.Status(XmSparse_MatrixAlloc(&m, XM_SPARSE_BAND, 1, 1, 1, XM_INDEX_I32), XM_UNSUPPORTED,
                 "MatrixAlloc 对带状判不支持");
        c.Status(XmSparse_MatrixAlloc(&m, XM_SPARSE_BSR, 1, 1, 1, XM_INDEX_I32), XM_UNSUPPORTED,
                 "MatrixAlloc 对块稀疏判不支持");
        c.Check(m.rows == 7 && m.nnz == 11, "MatrixAlloc 不支持路径同样不写出参");
    }

    // XmSparse_MatrixAllocValues：容量不足 ⇒ 坏参数且不挂上值数组
    {
        XmSparseMatrix m = {};
        c.Status(XmSparse_MatrixAlloc(&m, XM_SPARSE_CSR, 2, 2, 4, XM_INDEX_I64), XM_OK,
                 "矩阵分配成功");
        c.Status(XmSparse_MatrixAllocValues(&m, 1), XM_BAD_PARAM, "MatrixAllocValues 容量不足判坏参数");
        c.Check(m.values == nullptr && m.valuesOwned == 0, "MatrixAllocValues 失败时不挂值数组");
        XmSparse_MatrixFree(&m);
    }

    // XmSparse_ValidateMatrix：无出参，只看返回码
    {
        c.Status(XmSparse_ValidateMatrix(nullptr), XM_BAD_PARAM, "空矩阵校验判坏参数");
        XmSparseMatrix bad = {};
        c.Status(XmSparse_ValidateMatrix(&bad), XM_BAD_PARAM, "未填充矩阵校验判坏参数");
        c.Status(XmSparse_MatrixAlloc(&bad, XM_SPARSE_COO, 1, 1, 1, XM_INDEX_I64), XM_BAD_PARAM,
                 "COO 不可作矩阵校验");
    }

    // XmSparse_ConvertAsk：失败时不写需求数
    {
        XmSparseMatrix src = {};
        c.Status(MakeSquare(&src), XM_OK, "源方阵构造成功");
        int64_t reqNnz  = kSentinelI64;
        int64_t reqByte = kSentinelI64;
        c.Status(XmSparse_ConvertAsk(&src, XM_SPARSE_BAND, &reqNnz, &reqByte), XM_UNSUPPORTED,
                 "ConvertAsk 对带状判不支持");
        c.Check(reqNnz == kSentinelI64 && reqByte == kSentinelI64,
                "ConvertAsk 失败时不写需求数出参");
        c.Status(XmSparse_ConvertAsk(nullptr, XM_SPARSE_CSC, &reqNnz, &reqByte), XM_BAD_PARAM,
                 "ConvertAsk 空源判坏参数");
        c.Check(reqNnz == kSentinelI64, "ConvertAsk 空源时不写需求数出参");
        XmSparse_MatrixFree(&src);
    }

    // XmSparse_Convert / XmSparse_Assemble / XmSparse_CsrToCoo：
    //   容量不足 ⇒ XM_OVERFLOW 且**写需求数**；其它失败 ⇒ 一律不写
    {
        XmSparseMatrix src = {};
        c.Status(MakeSquare(&src), XM_OK, "源方阵构造成功");

        XmSparseMatrix small = {};
        c.Status(XmSparse_MatrixAlloc(&small, XM_SPARSE_CSC, 2, 2, 3, XM_INDEX_I64), XM_OK,
                 "容量不足的目标分配成功");
        c.Status(XmSparse_MatrixAllocValues(&small, 3), XM_OK, "容量不足的值数组分配成功");
        int64_t written = kSentinelI64;
        c.Status(XmSparse_Convert(&src, &small, &written), XM_OVERFLOW, "Convert 容量不足判溢出");
        c.Check(written == 4, "XM_OVERFLOW 写需求数（Convert）");
        c.Check(small.nnz == 3 && small.sorted == 0, "XM_OVERFLOW 时目标矩阵不被写入");
        XmSparse_MatrixFree(&small);

        XmSparseMatrix same = {};
        c.Status(XmSparse_MatrixAlloc(&same, XM_SPARSE_CSR, 2, 2, 4, XM_INDEX_I64), XM_OK,
                 "同格式目标分配成功");
        c.Status(XmSparse_MatrixAllocValues(&same, 4), XM_OK, "同格式目标值数组分配成功");
        written = kSentinelI64;
        c.Status(XmSparse_Convert(&src, &same, &written), XM_BAD_PARAM, "Convert 同格式判坏参数");
        c.Check(written == kSentinelI64, "XM_BAD_PARAM 不写需求数出参（Convert）");
        XmSparse_MatrixFree(&same);

        // COO → CSR：容量不足写需求数
        XmSparseCoo coo = {};
        c.Status(XmSparse_CooAlloc(&coo, 2, XM_INDEX_I64), XM_OK, "COO 分配成功");
        c.Status(XmSparse_CooAllocValues(&coo, 2), XM_OK, "COO 值数组分配成功");
        int64_t* ri = static_cast<int64_t*>(coo.rowIdx.data);
        int64_t* ci = static_cast<int64_t*>(coo.colIdx.data);
        ri[0]        = 0;
        ci[0]        = 0;
        ri[1]        = 1;
        ci[1]        = 1;
        coo.values[0] = 1.0;
        coo.values[1] = 2.0;

        XmSparseMatrix dst = {};
        c.Status(XmSparse_MatrixAlloc(&dst, XM_SPARSE_CSR, 2, 2, 1, XM_INDEX_I64), XM_OK,
                 "容量不足的装配目标分配成功");
        c.Status(XmSparse_MatrixAllocValues(&dst, 1), XM_OK, "容量不足的装配目标值数组分配成功");
        written = kSentinelI64;
        c.Status(XmSparse_Assemble(&coo, 2, 2, &dst, &written), XM_OVERFLOW, "Assemble 容量不足判溢出");
        c.Check(written == 2, "XM_OVERFLOW 写需求数（Assemble，去重后的组数）");
        c.Check(dst.nnz == 1, "XM_OVERFLOW 时装配目标不被写入");
        XmSparse_MatrixFree(&dst);

        // COO → CSR：越界判坏参数且不写需求数
        ci[1] = 7;
        written = kSentinelI64;
        c.Status(XmSparse_Assemble(&coo, 2, 2, &dst, &written), XM_BAD_PARAM, "Assemble 越界判坏参数");
        c.Check(written == kSentinelI64, "XM_BAD_PARAM 不写需求数出参（Assemble）");
        ci[1] = 1;

        // CSR → COO：容量不足写需求数
        XmSparseCoo cooSmall = {};
        c.Status(XmSparse_CooAlloc(&cooSmall, 1, XM_INDEX_I64), XM_OK, "容量不足的 COO 分配成功");
        c.Status(XmSparse_CooAllocValues(&cooSmall, 1), XM_OK, "容量不足的 COO 值数组分配成功");
        written = kSentinelI64;
        c.Status(XmSparse_CsrToCoo(&src, &cooSmall, &written), XM_OVERFLOW, "CsrToCoo 容量不足判溢出");
        c.Check(written == 4, "XM_OVERFLOW 写需求数（CsrToCoo）");
        c.Check(cooSmall.nnz == 1, "XM_OVERFLOW 时 COO 目标不被写入");
        XmSparse_CooFree(&cooSmall);

        // CSR → COO：源非 CSR ⇒ 坏参数且不写需求数
        XmSparseMatrix csc = {};
        c.Status(XmSparse_MatrixAlloc(&csc, XM_SPARSE_CSC, 2, 2, 4, XM_INDEX_I64), XM_OK,
                 "CSC 分配成功");
        c.Status(XmSparse_MatrixAllocValues(&csc, 4), XM_OK, "CSC 值数组分配成功");
        XmSparseCoo coo2 = {};
        c.Status(XmSparse_CooAlloc(&coo2, 4, XM_INDEX_I64), XM_OK, "COO 分配成功");
        c.Status(XmSparse_CooAllocValues(&coo2, 4), XM_OK, "COO 值数组分配成功");
        written = kSentinelI64;
        c.Status(XmSparse_CsrToCoo(&csc, &coo2, &written), XM_BAD_PARAM, "CsrToCoo 对 CSC 判坏参数");
        c.Check(written == kSentinelI64, "XM_BAD_PARAM 不写需求数出参（CsrToCoo）");
        XmSparse_CooFree(&coo2);
        XmSparse_MatrixFree(&csc);
        XmSparse_CooFree(&coo);
        XmSparse_MatrixFree(&src);
    }
}

// ───────────────────────────────────────────────────────────────────────────
// Ask 族的失败契约（22 篇 §3.1「失败不写出参」的运行时断言锚）
// ───────────────────────────────────────────────────────────────────────────

/// 触发「目标侧字节数估算的乘积溢出」的**最小**维度（`INT64_MAX / 8`）
/// @note `(rows + 1) * 8 = (INT64_MAX/8 + 1) * 8 = INT64_MAX + 1`
///       ⇒ `CheckedBytes` 的乘积溢出判 `XM_BAD_PARAM`。
/// @note 取**最小**值（而不是更大的整数）⇒ 带状那条在**修前实现**上要遍历的
///       轮数最少（`BandNnz` 跑 `rows` 轮）⇒ 量具自证可在任务时限内跑完。
/// @note 这是**纯 `int64_t` 参数** ⇒ 构造**零内存开销**：空 COO（装配）、空带
///       （带状）、无已存块（块稀疏）三种构造都不分配任何矩阵数据 ⇒ 失败路径
///       **可在单元测试内廉价触发**（不必注入分配器、也不必真造天文数字内存）。
constexpr int64_t kHugeDim = 1152921504606846975LL;   // = INT64_MAX / 8

/// 三个 `Ask` 入口的失败路径：**需求数出参与字节数出参都逐字节保持哨兵**
/// @note 判据来源：22 篇 §3.1「失败不写出参」（除 `XM_OVERFLOW` 写需求数外，
///       其余失败一律不写）；公共头 `Formats.h` 的三处 `@param[out] requiredNnz
///       …（失败时不写）` 即是这条承诺的公共面。
/// @note **失败码集合未变**（三条路径都是 `XM_BAD_PARAM`）⇒ 本组断言只盯出参
///       守值，不新增失败码。
/// @note 断言是**整数逐字节精确比对**（`int64_t` 无填充 ⇒ 等价于逐字节比对）
///       ⇒ 容差恒为 0；判据来源内嵌在失败文本里（L1 套件的 `tolSrc` 内嵌写法）。
void RunAskOutParamContract(xmt::Case& c)
{
    // ── XmSparse_AssembleAsk：行数极大 ⇒ 行指针字节数溢出 ────────────────
    {
        XmSparseCoo coo = {};
        c.Status(XmSparse_CooAlloc(&coo, 0, XM_INDEX_I64), XM_OK, "空 COO 分配成功（零分配）");
        int64_t reqNnz  = kSentinelI64;
        int64_t reqByte = kSentinelI64;
        c.Status(XmSparse_AssembleAsk(&coo, kHugeDim, kHugeDim, &reqNnz, &reqByte), XM_BAD_PARAM,
                 "AssembleAsk 行数极大（行指针字节数估算溢出）判坏参数");
        c.Check(reqNnz == kSentinelI64,
                "[tolSrc: 22 篇 §3.1 失败不写出参] XM_BAD_PARAM 时 AssembleAsk 不写需求数出参");
        c.Check(reqByte == kSentinelI64,
                "[tolSrc: 22 篇 §3.1 失败不写出参] XM_BAD_PARAM 时 AssembleAsk 不写字节数出参");

        // 阴性对照：正常维度 ⇒ 成功且两个出参都写齐（证明写路径本身是通的）
        int64_t okNnz  = kSentinelI64;
        int64_t okByte = kSentinelI64;
        c.Status(XmSparse_AssembleAsk(&coo, 4, 4, &okNnz, &okByte), XM_OK,
                 "AssembleAsk 正常维度成功（阴性对照）");
        c.Check(okNnz == 0, "[tolSrc: 空 COO ⇒ 去重后 0 个非零元] AssembleAsk 成功时写需求数");
        c.Check(okByte == 40, "[tolSrc: (rows+1)*8 = 5*8 = 40，空 COO 不含值段] AssembleAsk 成功时写字节数");
        XmSparse_CooFree(&coo);
    }

    // ── XmSparse_BandToCsrAsk：行数极大 ⇒ 行指针字节数溢出 ────────────────
    {
        // 空带（cols == 0 ⇒ 带缓冲为空 ⇒ data 必须为 NULL；ld 只需 >= 1）
        XmSparseBand band = {};
        band.structSize = sizeof(XmSparseBand);
        band.rows       = kHugeDim;
        band.cols       = 0;
        band.lower      = 0;
        band.upper      = 0;
        band.ld         = 1;
        band.data       = nullptr;
        band.dataOwned  = 0;
        int64_t reqNnz  = kSentinelI64;
        int64_t reqByte = kSentinelI64;
        c.Status(XmSparse_BandToCsrAsk(&band, XM_INDEX_I64, &reqNnz, &reqByte), XM_BAD_PARAM,
                 "BandToCsrAsk 行数极大（行指针字节数估算溢出）判坏参数");
        c.Check(reqNnz == kSentinelI64,
                "[tolSrc: 22 篇 §3.1 失败不写出参] XM_BAD_PARAM 时 BandToCsrAsk 不写需求数出参");
        c.Check(reqByte == kSentinelI64,
                "[tolSrc: 22 篇 §3.1 失败不写出参] XM_BAD_PARAM 时 BandToCsrAsk 不写字节数出参");

        // 阴性对照：正常带状 ⇒ 成功且两个出参都写齐
        XmSparseBand okBand = {};
        c.Status(XmSparse_BandAlloc(&okBand, 3, 3, 0, 0), XM_OK, "正常带状分配成功（阴性对照）");
        int64_t okNnz  = kSentinelI64;
        int64_t okByte = kSentinelI64;
        c.Status(XmSparse_BandToCsrAsk(&okBand, XM_INDEX_I64, &okNnz, &okByte), XM_OK,
                 "BandToCsrAsk 正常带状成功（阴性对照）");
        c.Check(okNnz == 3, "[tolSrc: 3x3 对角带 ⇒ 3 个带内位置] BandToCsrAsk 成功时写需求数");
        c.Check(okByte == 80, "[tolSrc: (rows+1)*8 + nnz*8 + nnz*8 = 32+24+24 = 80] BandToCsrAsk 成功时写字节数");
        XmSparse_BandFree(&okBand);
    }

    // ── XmSparse_BsrToCsrAsk：逻辑行数极大 ⇒ 行指针字节数溢出 ────────────
    {
        // 块行高 = 逻辑行数 ⇒ 块行数 = 1 ⇒ 块行指针只要 2 项；无已存块 ⇒ 块数据缓冲为空
        XmIndexArray bsRow = {};
        c.Status(XmSparse_IndexArrayAlloc(&bsRow, 2, XM_INDEX_I64), XM_OK, "BSR 块行指针分配成功");
        XmIndexArray bsCol = {};
        c.Status(XmSparse_IndexArrayAlloc(&bsCol, 0, XM_INDEX_I64), XM_OK, "BSR 块列索引分配成功");
        XmSparseBsr bsr = {};
        bsr.structSize      = sizeof(XmSparseBsr);
        bsr.blockRows       = kHugeDim;
        bsr.blockCols       = 1;
        bsr.logicalRows     = kHugeDim;
        bsr.logicalCols     = 1;
        bsr.nnzBlocks       = 0;
        bsr.rowPtr          = bsRow;   // [0, 0]：首项 0、末项 = nnzBlocks = 0
        bsr.colIdx          = bsCol;
        bsr.blockValues     = nullptr;
        bsr.blockValuesOwned = 0;
        int64_t reqNnz  = kSentinelI64;
        int64_t reqByte = kSentinelI64;
        c.Status(XmSparse_BsrToCsrAsk(&bsr, XM_INDEX_I64, &reqNnz, &reqByte), XM_BAD_PARAM,
                 "BsrToCsrAsk 逻辑行数极大（行指针字节数估算溢出）判坏参数");
        c.Check(reqNnz == kSentinelI64,
                "[tolSrc: 22 篇 §3.1 失败不写出参] XM_BAD_PARAM 时 BsrToCsrAsk 不写需求数出参");
        c.Check(reqByte == kSentinelI64,
                "[tolSrc: 22 篇 §3.1 失败不写出参] XM_BAD_PARAM 时 BsrToCsrAsk 不写字节数出参");
        XmSparse_IndexArrayFree(&bsRow);
        XmSparse_IndexArrayFree(&bsCol);

        // 阴性对照：正常块稀疏 ⇒ 成功且两个出参都写齐
        XmSparseBsr okBsr = {};
        c.Status(XmSparse_BsrAlloc(&okBsr, 2, 2, 4, 4, 1, XM_INDEX_I64), XM_OK,
                 "正常块稀疏分配成功（阴性对照）");
        int64_t* okRow = static_cast<int64_t*>(okBsr.rowPtr.data);
        okRow[0]       = 0;
        okRow[1]       = 1;
        okRow[2]       = 1;
        static_cast<int64_t*>(okBsr.colIdx.data)[0] = 0;
        int64_t okNnz  = kSentinelI64;
        int64_t okByte = kSentinelI64;
        c.Status(XmSparse_BsrToCsrAsk(&okBsr, XM_INDEX_I64, &okNnz, &okByte), XM_OK,
                 "BsrToCsrAsk 正常块稀疏成功（阴性对照）");
        c.Check(okNnz == 4, "[tolSrc: 1 个 2x2 已存块 ⇒ 覆盖 4 个逻辑位置] BsrToCsrAsk 成功时写需求数");
        c.Check(okByte == 104,
                "[tolSrc: (rows+1)*8 + nnz*8 + nnz*8 = 40+32+32 = 104] BsrToCsrAsk 成功时写字节数");
        XmSparse_BsrFree(&okBsr);
    }
}

// ───────────────────────────────────────────────────────────────────────────
// 重排族的失败契约
// ───────────────────────────────────────────────────────────────────────────

/// 重排族：opts 必填、保留字段必为 0、AMD/ND 判不支持、失败不写置换
void RunOrderingContract(xmt::Case& c)
{
    XmSparseMatrix a = {};
    c.Status(MakeSquare(&a), XM_OK, "待重排矩阵构造成功");

    std::vector<int64_t> perm(2, kSentinelI64);
    std::vector<int64_t> iperm(2, kSentinelI64);
    XmOrderingResult res = {};
    res.structSize   = sizeof(XmOrderingResult);
    res.bandwidth    = kSentinelI64;
    res.fillEstimate = kSentinelI64;
    FillSentinel(&res.ordering);

    XmOrderingOpts opts = {};
    opts.structSize      = sizeof(XmOrderingOpts);
    opts.ordering        = XM_ORDER_RCM;

    // opts 必填：缺省即非法（**不是**"不重排"）
    c.Status(XmSparse_Order(&a, nullptr, perm.data(), iperm.data(), &res), XM_BAD_PARAM,
             "重排选项缺省判坏参数（默认不重排靠显式 XM_ORDER_NONE 落实）");
    c.Check(perm[0] == kSentinelI64 && iperm[0] == kSentinelI64 && res.bandwidth == kSentinelI64,
            "重排失败时不写置换与结果");

    // 保留字段非 0 ⇒ 坏参数
    opts.reserved[3] = 1;
    c.Status(XmSparse_Order(&a, &opts, perm.data(), iperm.data(), &res), XM_BAD_PARAM,
             "重排选项保留字段非 0 判坏参数");
    c.Check(perm[0] == kSentinelI64 && res.bandwidth == kSentinelI64, "重排失败时不写置换与结果");
    opts.reserved[3] = 0;

    // AMD / ND ⇒ 不支持（且不写置换）
    opts.ordering = XM_ORDER_AMD;
    c.Status(XmSparse_Order(&a, &opts, perm.data(), iperm.data(), &res), XM_UNSUPPORTED,
             "AMD 本批未实现判不支持");
    c.Check(perm[0] == kSentinelI64 && res.bandwidth == kSentinelI64, "重排不支持路径不写置换");
    opts.ordering = XM_ORDER_ND;
    c.Status(XmSparse_Order(&a, &opts, perm.data(), iperm.data(), &res), XM_UNSUPPORTED,
             "ND 本批未实现判不支持");
    c.Check(perm[0] == kSentinelI64, "重排不支持路径不写置换");

    // 带宽度量：置换越界 ⇒ 坏参数且不写带宽
    int64_t bandwidth = kSentinelI64;
    const int64_t badPerm[2] = {0, 9};
    c.Status(XmSparse_Bandwidth(&a, badPerm, &bandwidth), XM_BAD_PARAM, "带宽度量的置换越界判坏参数");
    c.Check(bandwidth == kSentinelI64, "带宽度量失败时不写出参");
    c.Status(XmSparse_Bandwidth(nullptr, nullptr, &bandwidth), XM_BAD_PARAM, "带宽度量空矩阵判坏参数");
    c.Check(bandwidth == kSentinelI64, "带宽度量空矩阵时不写出参");

    XmSparse_MatrixFree(&a);
}

// ───────────────────────────────────────────────────────────────────────────
// 图族与最短路族的失败契约
// ───────────────────────────────────────────────────────────────────────────

/// 图族：构图失败不写图；拓扑序遇环判 XM_DOMAIN 且不写；无向图不判拓扑序
void RunGraphContract(xmt::Case& c)
{
    // 构图：端点越界 ⇒ 坏参数且不写图
    {
        XmGraph g = {};
        g.structSize = sizeof(XmGraph);
        g.nodeCount  = 123;
        g.edgeCount  = 456;
        const int64_t from[1] = {0};
        const int64_t to[1]   = {9};
        const double  w[1]    = {1.0};
        XmGraphBuildOpts opts = {};
        opts.structSize       = sizeof(XmGraphBuildOpts);
        opts.nodeCount        = 3;
        opts.edgeCount        = 1;
        opts.directed         = 1;
        opts.weighted         = 1;
        c.Status(XmSparse_GraphBuild(&opts, from, to, w, &g), XM_BAD_PARAM, "构图端点越界判坏参数");
        c.Check(g.nodeCount == 123 && g.edgeCount == 456 && g.adjacency == nullptr,
                "构图失败时不写出参（不产生半成品图）");

        opts.reserved[0] = 1;
        c.Status(XmSparse_GraphBuild(&opts, from, to, w, &g), XM_BAD_PARAM,
                 "构图选项保留字段非 0 判坏参数");
        c.Check(g.nodeCount == 123 && g.adjacency == nullptr, "构图失败时不写出参");
        opts.reserved[0] = 0;

        c.Status(XmSparse_GraphBuild(nullptr, from, to, w, &g), XM_BAD_PARAM, "构图空选项判坏参数");
        c.Check(g.nodeCount == 123, "构图空选项时不写出参");
    }

    // 有向图：0→1, 1→2, 2→0（含环）⇒ 拓扑序不存在
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        from.push_back(0);
        to.push_back(1);
        from.push_back(1);
        to.push_back(2);
        from.push_back(2);
        to.push_back(0);
        std::vector<double> w(3, 1.0);
        XmGraph g = {};
        c.Status(MakeGraph(3, from, to, w, 1, &g), XM_OK, "有向含环图构造成功");

        std::vector<int64_t> order(3, kSentinelI64);
        int64_t orderCount = kSentinelI64;
        c.Status(XmSparse_GraphTopologicalOrder(&g, order.data(), &orderCount), XM_DOMAIN,
                 "有环图的拓扑序判值域外");
        c.Check(order[0] == kSentinelI64 && orderCount == kSentinelI64,
                "拓扑序失败时不写任何出参（22 篇 §3.1）");

        // 连通分量与度数：失败路径不写出参
        std::vector<int64_t> comp(3, kSentinelI64);
        int64_t compCount = kSentinelI64;
        c.Status(XmSparse_GraphComponents(nullptr, comp.data(), &compCount), XM_BAD_PARAM,
                 "空图的连通分量判坏参数");
        c.Check(comp[0] == kSentinelI64 && compCount == kSentinelI64, "连通分量失败时不写出参");

        std::vector<int64_t> od(3, kSentinelI64);
        std::vector<int64_t> id(3, kSentinelI64);
        std::vector<int64_t> td(3, kSentinelI64);
        c.Status(XmSparse_GraphDegrees(nullptr, od.data(), id.data(), td.data()), XM_BAD_PARAM,
                 "空图的度数统计判坏参数");
        c.Check(od[0] == kSentinelI64 && td[0] == kSentinelI64, "度数统计失败时不写出参");

        // 总度 ≡ 出度 + 入度：**与调用方给了哪些缓冲无关**
        c.Status(XmSparse_GraphDegrees(&g, nullptr, id.data(), td.data()), XM_OK,
                 "只给入度与总度的度数统计成功");
        c.Check(td[0] == 2 && td[1] == 2 && td[2] == 2,
                "有向图总度 = 出度 + 入度（不因未给出度缓冲而退化为入度）");
        c.Check(id[0] == 1 && id[1] == 1 && id[2] == 1, "有向图入度 = (1,1,1)");
        XmSparse_GraphFree(&g);
    }

    // 无向图不定义拓扑序 ⇒ 坏参数
    {
        const std::vector<int64_t> from(1, 0);
        const std::vector<int64_t> to(1, 1);
        const std::vector<double>  w(1, 1.0);
        XmGraph g = {};
        c.Status(MakeGraph(2, from, to, w, 0, &g), XM_OK, "无向图构造成功");
        std::vector<int64_t> order(2, kSentinelI64);
        int64_t orderCount = kSentinelI64;
        c.Status(XmSparse_GraphTopologicalOrder(&g, order.data(), &orderCount), XM_BAD_PARAM,
                 "无向图的拓扑序判坏参数");
        c.Check(order[0] == kSentinelI64 && orderCount == kSentinelI64, "拓扑序失败时不写出参");
        XmSparse_GraphFree(&g);
    }
}

// ───────────────────────────────────────────────────────────────────────────
// 分配失败注入（22 篇 §3.1「失败不写出参」的运行时断言锚）
// ───────────────────────────────────────────────────────────────────────────

/// 注入分配器的行为策略（**放在调用方的栈上**、经 `user` 传给分配器
/// ⇒ 无文件作用域可变状态，22 篇 §5）
struct AllocPolicy {
    bool   failAll;   ///< true = 任何分配都失败
    size_t failAbove; ///< > 此字节数的分配失败（`failAll` 为 false 时生效）
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，其余按策略失败
/// @note 释放必须放行：否则失败路径上"释放已分配的块"会变成泄漏（ASan 当场判红）。
/// @note 重分配（ptr != NULL 且 size > 0）走 `std::realloc`：失败时**原块保持有效**
///       （这正是 `XmMem_Realloc` 的契约）。
void* TestAlloc(void* ptr, size_t size, void* user)
{
    const AllocPolicy* pol = static_cast<const AllocPolicy*>(user);
    if (size == 0u) {
        std::free(ptr); /* 释放路径照常放行（默认分配器也是 malloc 家族） */
        return nullptr;
    }
    if ((pol != nullptr) && (pol->failAll || (size > pol->failAbove))) {
        return nullptr; /* 分配失败 ⇒ XmArena_Create / XmMem_Alloc 返回 XM_OOM */
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原（`XmMem_SetAllocator` 是**进程级**写）
class AllocGuard {
public:
    explicit AllocGuard(AllocPolicy& policy) : policy_(&policy)
    {
        XmMem_SetAllocator(&TestAlloc, policy_);
    }
    ~AllocGuard()
    {
        XmMem_SetAllocator(nullptr, nullptr); /* 还原默认分配器（并清掉 user 上下文） */
    }
    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(const AllocGuard&) = delete;

private:
    AllocPolicy* policy_;
};

/// 图族的**分配失败**路径：竞技场分配失败 ⇒ `XM_OOM` 且出参一个字节都不写
/// @note 判据来源：22 篇 §3.1「失败不写出参」。
/// @note 被测入口的**哪条路径**会失败：`XmSparse_GraphDegrees` 只在
///       「调用方只要总度、**没给**入度缓冲」时才需要另算入度 ⇒ 那条路径要走
///       竞技场分配 ⇒ 注入失败分配器后**必然**失败 ⇒ 失败路径可稳定触发。
/// @note 比对用**逐字节**（`memcmp`）而非逐元素：能分辨"写了 0"与"根本没写"
///       （22 篇 §3.1 的关键区分），也能发现"只写了一半"的中间态。
/// @note 断言是**整数逐字节精确比对**，不涉及任何浮点量 ⇒ 框架的 `tolSrc`
///       （浮点容差来源）机制在此**不适用**（它只挂在 `Near` / `Rel` 两个浮点
///       容差断言上；本断言没有浮点容差可注）。
void RunGraphAllocFailureContract(xmt::Case& c)
{
    // 输入必须在**默认分配器**下建好（注入失败分配器后连构图都会失败）
    std::vector<int64_t> from;
    std::vector<int64_t> to;
    from.push_back(0);
    to.push_back(1);
    from.push_back(1);
    to.push_back(2);
    from.push_back(2);
    to.push_back(0);
    std::vector<double> w(3, 1.0);
    XmGraph g = {};
    c.Status(MakeGraph(3, from, to, w, 1, &g), XM_OK, "分配失败用例的输入图构造成功");

    // 出参预置哨兵（≠ 任何合法度数 ⇒ "写了 0"与"根本没写"可区分）
    std::vector<int64_t> od(3, kSentinelI64);
    std::vector<int64_t> td(3, kSentinelI64);
    // 快照：调用前的出参内容（逐字节）
    std::vector<unsigned char> snap_od(od.size() * sizeof(int64_t));
    std::vector<unsigned char> snap_td(td.size() * sizeof(int64_t));
    std::memcpy(snap_od.data(), od.data(), snap_od.size());
    std::memcpy(snap_td.data(), td.data(), snap_td.size());

    // 注入「任何分配都失败」的分配器 ⇒ 竞技场分配必然失败
    {
        AllocPolicy policy{true, static_cast<size_t>(-1)};
        AllocGuard guard(policy);

        // 只给出度与总度、**不给入度缓冲** ⇒ 入度须另算 ⇒ 走竞技场分配
        const XmStatus st = XmSparse_GraphDegrees(&g, od.data(), nullptr, td.data());
        c.Status(st, XM_OOM, "分配失败 ⇒ XmSparse_GraphDegrees 返回 XM_OOM");
        c.Check(std::memcmp(snap_od.data(), od.data(), snap_od.size()) == 0,
                "XM_OOM 时出度出参逐字节未被改动（一个字节都没写）");
        c.Check(std::memcmp(snap_td.data(), td.data(), snap_td.size()) == 0,
                "XM_OOM 时总度出参逐字节未被改动（一个字节都没写）");
    }

    // 还原分配器 ⇒ 同一调用重新成功 ⇒ 证明失败**确由分配造成**（否则是"永远红"的假绿）
    {
        std::vector<int64_t> od2(3, kSentinelI64);
        std::vector<int64_t> td2(3, kSentinelI64);
        c.Status(XmSparse_GraphDegrees(&g, od2.data(), nullptr, td2.data()), XM_OK,
                 "还原分配器后 XmSparse_GraphDegrees 重新返回 XM_OK");
        c.Check(od2[0] == 1 && od2[1] == 1 && od2[2] == 1, "有向图出度 = (1,1,1)");
        c.Check(td2[0] == 2 && td2[1] == 2 && td2[2] == 2,
                "有向图总度 = 出度 + 入度 = (2,2,2)（入度在竞技场缓冲里另算）");
    }

    XmSparse_GraphFree(&g);
}

/// 最短路族：负权判 XM_DOMAIN、负环判本层专有码，两条都不写出参
void RunPathContract(xmt::Case& c)
{
    // 负权图：Dijkstra 判值域外（不是"算出负距离"）
    {
        const std::vector<int64_t> from(2, 0);
        std::vector<int64_t>       to(2, 1);
        to[1] = 2;
        std::vector<double> w(2, 1.0);
        w[1] = -1.0;
        XmGraph g = {};
        c.Status(MakeGraph(3, from, to, w, 1, &g), XM_OK, "含负权的图构造成功");

        std::vector<double>  dist(3, kSentinel);
        std::vector<int64_t> pred(3, kSentinelI64);
        XmErrBound err = {};
        err.abs = kSentinel;
        err.rel = kSentinel;
        c.Status(XmSparse_ShortestPathDijkstra(&g, 0, dist.data(), pred.data(), &err), XM_DOMAIN,
                 "含负权图上 Dijkstra 判值域外");
        c.Check(dist[0] == kSentinel && pred[0] == kSentinelI64, "Dijkstra 失败时不写出参");
        c.Check(err.abs == kSentinel && err.rel == kSentinel, "Dijkstra 失败时不写误差界出参");

        // 源点越界 ⇒ 坏参数且不写出参
        c.Status(XmSparse_ShortestPathDijkstra(&g, 9, dist.data(), pred.data(), &err), XM_BAD_PARAM,
                 "Dijkstra 源点越界判坏参数");
        c.Check(dist[0] == kSentinel && pred[0] == kSentinelI64, "Dijkstra 坏参数路径不写出参");
        c.Check(err.abs == kSentinel && err.rel == kSentinel, "Dijkstra 坏参数路径不写误差界出参");

        // 误差界出参为空 ⇒ 坏参数（03 篇 §3.3：err 必填）
        c.Status(XmSparse_ShortestPathDijkstra(&g, 0, dist.data(), pred.data(), nullptr),
                 XM_BAD_PARAM, "Dijkstra 的误差界出参为空判坏参数");
        XmSparse_GraphFree(&g);
    }

    // 负环图：Bellman–Ford 判本层专有码（与 XM_DOMAIN 可区分）
    {
        std::vector<int64_t> from;
        std::vector<int64_t> to;
        from.push_back(0);
        to.push_back(1);
        from.push_back(1);
        to.push_back(2);
        from.push_back(2);
        to.push_back(0);
        std::vector<double> w(3, 1.0);
        w[1] = -3.0;   // 环总权 = 1 − 3 + 1 = −1 < 0
        XmGraph g = {};
        c.Status(MakeGraph(3, from, to, w, 1, &g), XM_OK, "含负环的图构造成功");

        std::vector<double>  dist(3, kSentinel);
        std::vector<int64_t> pred(3, kSentinelI64);
        XmErrBound err = {};
        err.abs = kSentinel;
        err.rel = kSentinel;
        c.Status(XmSparse_ShortestPathBellmanFord(&g, 0, dist.data(), pred.data(), &err),
                 XM_SPARSE_NEGATIVE_CYCLE, "含负环图上 Bellman-Ford 判负环检出");
        c.Check(dist[0] == kSentinel && pred[0] == kSentinelI64, "负环失败时不写出参");
        c.Check(err.abs == kSentinel && err.rel == kSentinel, "负环失败时不写误差界出参");
        c.Check(XM_SPARSE_NEGATIVE_CYCLE != XM_DOMAIN, "负环码与 XM_DOMAIN 可区分");

        // 误差界出参为空 ⇒ 坏参数（03 篇 §3.3：err 必填）
        c.Status(XmSparse_ShortestPathBellmanFord(&g, 0, dist.data(), pred.data(), nullptr),
                 XM_BAD_PARAM, "Bellman–Ford 的误差界出参为空判坏参数");
        XmSparse_GraphFree(&g);
    }
}

// ───────────────────────────────────────────────────────────────────────────
// 求解器接口契约（08 篇 §6 锚点 19–23）
// ───────────────────────────────────────────────────────────────────────────

/// 求解器：四类失败语义、两段式一致、err 出参、残差独立计算
void RunSolverContract(xmt::Case& c)
{
    XmSparseMatrix a = {};
    c.Status(MakeSquare(&a), XM_OK, "待求解方阵构造成功");

    const double rhs[2] = {5.0, 6.0};

    XmSparseProblem p    = {};
    p.structSize         = sizeof(XmSparseProblem);
    p.matrix             = &a;
    p.rhs                = rhs;
    p.factored           = 0;

    XmSparseSolverOpts o = {};
    o.structSize         = sizeof(XmSparseSolverOpts);
    o.fillLimit          = 1234;
    o.tolerance          = 1e-9;

    // ── 能力探测：恒判不支持，且不写出参 ──
    {
        XmSparseSolverQuery q = {};
        q.structSize         = sizeof(XmSparseSolverQuery);
        q.supported          = 9;   // 哨兵
        q.estimatedNnz       = -1;  // 哨兵
        c.Status(XmSparse_SolverCapability(&q), XM_UNSUPPORTED,
                 "能力探测恒判不支持（本层不含任何求解后端）");
        c.Check(q.supported == 9 && q.estimatedNnz == -1, "能力探测失败时不写出参");
        c.Status(XmSparse_SolverCapability(nullptr), XM_BAD_PARAM, "能力探测空出参判坏参数");
    }

    // ── 成功路径：残差由 XMath 独立重算（锚点 23）──
    {
        XmSparseSolverVtable vt = {};
        vt.structSize            = sizeof(XmSparseSolverVtable);
        vt.query                 = MockQuerySupported;
        vt.solve                 = MockSolveOkLyingResidual;
        vt.release               = nullptr;

        XmErrBound err = {};
        double      x[2] = {kSentinel, kSentinel};
        XmSparseSolveReport rep = {};
        rep.structSize   = sizeof(XmSparseSolveReport);
        rep.err          = &err;
        rep.residualNorm = kSentinel;
        rep.iterations   = kSentinelI64;
        rep.fillActual   = kSentinelI64;
        rep.fillLimit    = kSentinelI64;
        rep.rcond        = kSentinel;
        rep.tolerance    = kSentinel;
        rep.cert         = XM_CERT_EXACT;   // 哨兵

        c.Status(XmSparse_Solve(&vt, &p, &o, x, &rep), XM_OK, "假后端求解成功");
        // 期望残差（异路：本套件自己的稠密数组）：x = b = [5,6] ⇒ Ax = [17,39]
        const double ax0 = 1.0 * 5.0 + 2.0 * 6.0;
        const double ax1 = 3.0 * 5.0 + 4.0 * 6.0;
        const double d0  = std::fabs(ax0 - 5.0);
        const double d1  = std::fabs(ax1 - 6.0);
        const double want = (d0 > d1) ? d0 : d1;
        c.Ulp("锚点 23：报告残差 = XMath 实测值（后端谎报的 12345 被覆写）", rep.residualNorm, want,
              0.0);
        c.Check(rep.iterations == 1, "后端自报的迭代次数被保留（本层只覆写残差）");
        c.Check(rep.fillLimit == 1234, "生效的填充上限取自 opts");
        c.Ulp("生效的容差取自 opts", rep.tolerance, 1e-9, 0.0);
        c.Check(rep.cert == XM_CERT_UNVERIFIED, "可判定性登记为未验证（稀疏直接法给不出可计算上界）");
        c.Check(Xm_IsInf(err.abs) && Xm_IsInf(err.rel), "误差界按未知登记（+Inf）");
        c.Check(rep.status == XM_SOLVE_OK, "求解报告的状态为成功");
        c.Ulp("解向量取自后端", x[0], 5.0, 0.0);
    }

    // ── 锚点 19：奇异 ⇒ 本层段码，且解与报告不被本层写入 ──
    {
        XmSparseSolverVtable vt = {};
        vt.structSize            = sizeof(XmSparseSolverVtable);
        vt.query                 = MockQuerySupported;
        vt.solve                 = MockSolveSingular;

        XmErrBound err = {};
        double      x[2] = {kSentinel, kSentinel};
        XmSparseSolveReport rep = {};
        rep.structSize   = sizeof(XmSparseSolveReport);
        rep.err          = &err;
        rep.residualNorm = kSentinel;
        rep.iterations   = kSentinelI64;
        rep.fillActual   = kSentinelI64;
        rep.fillLimit    = kSentinelI64;
        c.Status(XmSparse_Solve(&vt, &p, &o, x, &rep), XM_SPARSE_SINGULAR,
                 "锚点 19：奇异映射为本层专有段码");
        c.Ulp("奇异失败时解向量不被写入", x[0], kSentinel, 0.0);
        c.Ulp("奇异失败时报告的残差不被写入", rep.residualNorm, kSentinel, 0.0);
        c.Check(rep.iterations == kSentinelI64, "奇异失败时报告的迭代数不被写入");
        c.Check(rep.fillActual == kSentinelI64, "奇异失败时报告的填充量不被写入");
    }

    // ── 锚点 20：填充超限 ⇒ 独立失败码，填充量可从报告读出 ──
    {
        XmSparseSolverVtable vt = {};
        vt.structSize            = sizeof(XmSparseSolverVtable);
        vt.query                 = MockQuerySupported;
        vt.solve                 = MockSolveFillLimit;

        XmErrBound err = {};
        double      x[2] = {kSentinel, kSentinel};
        XmSparseSolveReport rep = {};
        rep.structSize   = sizeof(XmSparseSolveReport);
        rep.err          = &err;
        rep.residualNorm = kSentinel;
        rep.iterations   = kSentinelI64;
        c.Status(XmSparse_Solve(&vt, &p, &o, x, &rep), XM_SPARSE_FILL_LIMIT,
                 "锚点 20：填充超限映射为独立失败码");
        c.Check(rep.fillActual == 99, "锚点 20：填充超限时实际填充量可从报告读出");
        c.Check(rep.fillLimit == 42, "锚点 20：填充超限时填充上限可从报告读出");
        c.Check(XM_SPARSE_FILL_LIMIT != XM_BAD_PARAM && XM_SPARSE_FILL_LIMIT != XM_NUMERIC &&
                    XM_SPARSE_FILL_LIMIT != XM_DOMAIN && XM_SPARSE_FILL_LIMIT != XM_OVERFLOW,
                "锚点 20：填充超限码与普通失败码可区分");
    }

    // ── 未收敛 ⇒ 本层专有码（与通用 XM_CONVERGENCE 可区分）──
    {
        XmSparseSolverVtable vt = {};
        vt.structSize            = sizeof(XmSparseSolverVtable);
        vt.query                 = MockQuerySupported;
        vt.solve                 = MockSolveNotConverged;

        XmErrBound err = {};
        double      x[2] = {kSentinel, kSentinel};
        XmSparseSolveReport rep = {};
        rep.structSize   = sizeof(XmSparseSolveReport);
        rep.err          = &err;
        rep.residualNorm = kSentinel;
        c.Status(XmSparse_Solve(&vt, &p, &o, x, &rep), XM_SPARSE_NOT_CONVERGED,
                 "未收敛映射为本层专有段码");
        c.Ulp("未收敛失败时解向量不被写入", x[0], kSentinel, 0.0);
        c.Check(XM_SPARSE_NOT_CONVERGED != XM_CONVERGENCE, "未收敛码与通用 XM_CONVERGENCE 可区分");
    }

    // ── 锚点 21：query 判不支持 ⇒ solve 判不支持（两段式一致）──
    {
        XmSparseSolverVtable vt = {};
        vt.structSize            = sizeof(XmSparseSolverVtable);
        vt.query                 = MockQueryUnsupported;
        vt.solve                 = MockSolveOkLyingResidual;

        XmErrBound err = {};
        double      x[2] = {kSentinel, kSentinel};
        XmSparseSolveReport rep = {};
        rep.structSize   = sizeof(XmSparseSolveReport);
        rep.err          = &err;
        rep.residualNorm = kSentinel;
        c.Status(XmSparse_Solve(&vt, &p, &o, x, &rep), XM_UNSUPPORTED,
                 "锚点 21：query 判不支持时 solve 判不支持");
        c.Ulp("两段式不一致时第二段未被执行（解向量仍是哨兵）", x[0], kSentinel, 0.0);
        c.Ulp("两段式不一致时报告未被写入", rep.residualNorm, kSentinel, 0.0);
    }

    // ── 锚点 22：err 出参为 NULL ⇒ 坏参数 ──
    {
        XmSparseSolverVtable vt = {};
        vt.structSize            = sizeof(XmSparseSolverVtable);
        vt.query                 = MockQuerySupported;
        vt.solve                 = MockSolveOkLyingResidual;

        double      x[2] = {kSentinel, kSentinel};
        XmSparseSolveReport rep = {};
        rep.structSize   = sizeof(XmSparseSolveReport);
        rep.err          = nullptr;
        rep.residualNorm = kSentinel;
        c.Status(XmSparse_Solve(&vt, &p, &o, x, &rep), XM_BAD_PARAM,
                 "锚点 22：误差界出参为空判坏参数");
        c.Ulp("err 为空时解向量不被写入", x[0], kSentinel, 0.0);
        c.Ulp("err 为空时报告不被写入", rep.residualNorm, kSentinel, 0.0);
    }

    // ── 没有后端 vtable ⇒ 未实现（绝不返回伪成功）──
    {
        XmSparseSolverVtable vt = {};
        vt.structSize            = sizeof(XmSparseSolverVtable);
        vt.query                 = nullptr;
        vt.solve                 = nullptr;

        XmErrBound err = {};
        double      x[2] = {kSentinel, kSentinel};
        XmSparseSolveReport rep = {};
        rep.structSize   = sizeof(XmSparseSolveReport);
        rep.err          = &err;
        c.Status(XmSparse_Solve(&vt, &p, &o, x, &rep), XM_NOT_IMPLEMENTED,
                 "无后端 vtable 判未实现（绝不返回伪成功）");
        c.Ulp("未实现时解向量不被写入", x[0], kSentinel, 0.0);
    }

    // ── 版本化结构的 structSize 不匹配 ⇒ 坏参数 ──
    {
        XmSparseSolverVtable vt = {};
        vt.structSize            = sizeof(XmSparseSolverVtable);
        vt.query                 = MockQuerySupported;
        vt.solve                 = MockSolveOkLyingResidual;

        XmErrBound err = {};
        double      x[2] = {kSentinel, kSentinel};
        XmSparseSolveReport rep = {};
        rep.structSize   = sizeof(XmSparseSolveReport);
        rep.err          = &err;

        XmSparseProblem badP   = p;
        badP.structSize        = sizeof(XmSparseProblem) - 1u;
        c.Status(XmSparse_Solve(&vt, &badP, &o, x, &rep), XM_BAD_PARAM, "问题结构尺寸不匹配判坏参数");

        XmSparseSolverOpts badO = o;
        badO.structSize         = sizeof(XmSparseSolverOpts) - 1u;
        c.Status(XmSparse_Solve(&vt, &p, &badO, x, &rep), XM_BAD_PARAM, "选项结构尺寸不匹配判坏参数");

        XmSparseSolveReport badR = rep;
        badR.structSize          = sizeof(XmSparseSolveReport) - 1u;
        c.Status(XmSparse_Solve(&vt, &p, &o, x, &badR), XM_BAD_PARAM, "报告结构尺寸不匹配判坏参数");

        XmSparseSolverOpts badO2 = o;
        badO2.reserved[2]        = 1;
        c.Status(XmSparse_Solve(&vt, &p, &badO2, x, &rep), XM_BAD_PARAM, "选项保留字段非 0 判坏参数");

        c.Ulp("参数非法时解向量不被写入", x[0], kSentinel, 0.0);
    }

    // ── 求解问题的形状要求：方阵且带值 ──
    {
        XmSparseSolverVtable vt = {};
        vt.structSize            = sizeof(XmSparseSolverVtable);
        vt.query                 = MockQuerySupported;
        vt.solve                 = MockSolveOkLyingResidual;

        XmErrBound err = {};
        double      x[2] = {kSentinel, kSentinel};
        XmSparseSolveReport rep = {};
        rep.structSize   = sizeof(XmSparseSolveReport);
        rep.err          = &err;

        // 仅结构矩阵没有可算的残差 ⇒ 坏参数
        XmSparseMatrix pattern = {};
        c.Status(XmSparse_MatrixAlloc(&pattern, XM_SPARSE_CSR, 2, 2, 0, XM_INDEX_I64), XM_OK,
                 "仅结构矩阵分配成功");
        XmSparseProblem pp = p;
        pp.matrix          = &pattern;
        c.Status(XmSparse_Solve(&vt, &pp, &o, x, &rep), XM_BAD_PARAM, "仅结构矩阵求解判坏参数");
        c.Ulp("仅结构矩阵失败时解向量不被写入", x[0], kSentinel, 0.0);
        XmSparse_MatrixFree(&pattern);
    }

    XmSparse_MatrixFree(&a);
}

// ───────────────────────────────────────────────────────────────────────────
// 本层段错误码
// ───────────────────────────────────────────────────────────────────────────

/// 段内码：四码两两可区分、文本非空、段外码返回 NULL
void RunStatusContract(xmt::Case& c)
{
    const XmStatus codes[4] = {XM_SPARSE_FILL_LIMIT, XM_SPARSE_SINGULAR, XM_SPARSE_NEGATIVE_CYCLE,
                                XM_SPARSE_NOT_CONVERGED};
    int distinct = 1;
    for (int i = 0; i < 4; ++i) {
        for (int j = (i + 1); j < 4; ++j) {
            if (codes[i] == codes[j]) {
                distinct = 0;
            }
        }
    }
    c.Check(distinct == 1, "本层四条段内码两两不相等");
    int inSegment = 1;
    for (int i = 0; i < 4; ++i) {
        if (XmStatus_Segment(codes[i]) != XM_SEG_SPARSE) {
            inSegment = 0;
        }
    }
    c.Check(inSegment == 1, "本层四条段内码的段号恒为 XM_SEG_SPARSE");
    c.Check(XM_SPARSE_NEGATIVE_CYCLE != XM_DOMAIN, "负环码与通用 XM_DOMAIN 可区分");
    c.Check(XM_SPARSE_SINGULAR != XM_BAD_PARAM && XM_SPARSE_FILL_LIMIT != XM_OVERFLOW,
            "本层段内码与通用码不重合");

    int textOk = 1;
    for (int i = 0; i < 4; ++i) {
        if (XmSparse_StatusText(codes[i]) == nullptr) {
            textOk = 0;
        }
    }
    c.Check(textOk == 1, "本层四码的文本均非 NULL（段内码文本由所属层提供）");
    int textDistinct = 1;
    for (int i = 0; i < 4; ++i) {
        for (int j = (i + 1); j < 4; ++j) {
            const char* ti = XmSparse_StatusText(codes[i]);
            const char* tj = XmSparse_StatusText(codes[j]);
            if ((ti != nullptr) && (tj != nullptr) && (std::strcmp(ti, tj) == 0)) {
                textDistinct = 0;
            }
        }
    }
    c.Check(textDistinct == 1, "本层四码的文本两两不同");
    c.Check(XmSparse_StatusText(XM_OK) == nullptr, "成功码不是错误码 ⇒ 文本返回 NULL");
    c.Check(XmSparse_StatusText(XM_BAD_PARAM) == nullptr, "段外通用码的文本返回 NULL（回落 Core）");
    c.Check(XmSparse_StatusText(XM_MAKE_STATUS(XM_SEG_SPARSE, 99)) == nullptr,
            "本段未登记序号码的文本返回 NULL");
}

// ───────────────────────────────────────────────────────────────────────────
// 结构纪律（08 篇 §6 锚点 24–26）
// ───────────────────────────────────────────────────────────────────────────

/// 读文件全文（失败返回 false）
bool ReadFile(const fs::path& path, std::string& out)
{
    std::ifstream f(path, std::ios::binary);
    if (!f) {
        return false;
    }
    out.assign(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
    return true;
}

/// 全部转小写（命中判定用大小写不敏感）
std::string Lower(const std::string& s)
{
    std::string r = s;
    std::transform(r.begin(), r.end(), r.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    return r;
}

/// 收集目录下的指定扩展名文件（递归，按路径排序）
std::vector<fs::path> CollectFiles(const fs::path& root, const std::string& ext)
{
    std::vector<fs::path> out;
    if (!fs::exists(root)) {
        return out;
    }
    for (const auto& entry : fs::recursive_directory_iterator(root)) {
        if (!entry.is_regular_file()) {
            continue;
        }
        if (entry.path().extension().string() == ext) {
            out.push_back(entry.path());
        }
    }
    std::sort(out.begin(), out.end());
    return out;
}

/// 统计小写文本中某关键字的命中次数
int64_t CountHits(const std::string& low, const char* needle)
{
    int64_t hits = 0;
    size_t pos   = low.find(needle);
    while (pos != std::string::npos) {
        ++hits;
        pos = low.find(needle, pos + 1);
    }
    return hits;
}

/// 结构纪律：公共头零后端命中、层内源码零后端命中（除非在编译期守卫内）、零稠密转接
void RunStructureDiscipline(xmt::Case& c)
{
    const fs::path root(XM_TEST_SOURCE_ROOT);
    const fs::path publicDir = root / "include" / "XMath" / "Sparse";
    const fs::path srcDir    = root / "src" / "Sparse";

    const std::vector<fs::path> publicHeaders = CollectFiles(publicDir, ".h");
    std::vector<fs::path>       srcFiles      = CollectFiles(srcDir, ".cpp");
    const std::vector<fs::path> srcHeaders    = CollectFiles(srcDir, ".h");

    c.Check(publicHeaders.size() >= 6, "结构纪律：公共头目录非空（扫描确实执行了）");
    c.Check(srcFiles.size() >= 9, "结构纪律：源文件目录非空（扫描确实执行了）");

    // 后端名关键字表（08 篇 §6 锚点 24/25）
    const char* const kBackendNames[] = {"cholmod", "umfpack", "mumps", "klu", "igraph", "boost/graph"};
    const size_t      kBackendCount  = sizeof(kBackendNames) / sizeof(kBackendNames[0]);

    // ── 锚点 24：公共头全文零后端命中 ──
    {
        int64_t hits = 0;
        for (const auto& f : publicHeaders) {
            std::string text;
            if (!ReadFile(f, text)) {
                c.Check(false, "结构纪律：公共头可读");
                continue;
            }
            const std::string low = Lower(text);
            for (size_t i = 0; i < kBackendCount; ++i) {
                hits += CountHits(low, kBackendNames[i]);
            }
        }
        c.Check(hits == 0, "锚点 24：公共头对后端名的全文命中数为 0");
        char msg[160];
        std::snprintf(msg, sizeof msg,
                      "锚点 24：公共头 %zu 个文件对 6 个后端名的全文命中数 = %lld",
                      publicHeaders.size(), static_cast<long long>(hits));
        std::printf("[SparseContract] %s\n", msg);
    }

    // ── 锚点 25：层内源码的后端名只能命中适配器文件且在编译期守卫内 ──
    {
        std::vector<fs::path> all = srcFiles;
        all.insert(all.end(), srcHeaders.begin(), srcHeaders.end());
        int64_t illegalHits = 0;
        int64_t wrongFile   = 0;
        int64_t totalHits   = 0;
        for (const auto& f : all) {
            std::string text;
            if (!ReadFile(f, text)) {
                c.Check(false, "结构纪律：层内源文件可读");
                continue;
            }
            const std::string name    = f.filename().string();
            const bool isAdapterFile   = (name == "BackendSuiteSparse.cpp") || (name == "BackendIgraph.cpp");
            const std::string low      = Lower(text);
            int64_t guardDepth         = 0;
            size_t scan                = 0;
            while (scan < text.size()) {
                const size_t eol = text.find('\n', scan);
                std::string line = text.substr(scan, ((eol == std::string::npos) ? text.size() : eol) - scan);
                const std::string lowLine = Lower(line);
                bool hit = false;
                for (size_t i = 0; i < kBackendCount; ++i) {
                    if (lowLine.find(kBackendNames[i]) != std::string::npos) {
                        hit = true;
                    }
                }
                if (hit) {
                    ++totalHits;
                    const bool isGuardDirective =
                        (line.rfind("#if", 0) == 0) || (line.rfind("#elif", 0) == 0);
                    if (!isAdapterFile) {
                        ++wrongFile;
                    } else if (!isGuardDirective && (guardDepth == 0)) {
                        ++illegalHits;
                    }
                }
                if (line.rfind("#if", 0) == 0) {
                    if (lowLine.find("xm_have_") != std::string::npos) {
                        ++guardDepth;
                    }
                } else if (line.rfind("#endif", 0) == 0) {
                    if (guardDepth > 0) {
                        --guardDepth;
                    }
                }
                if (eol == std::string::npos) {
                    break;
                }
                scan = eol + 1;
            }
        }
        c.Check(wrongFile == 0, "锚点 25：层内源码的后端名不命中非适配器文件");
        c.Check(illegalHits == 0, "锚点 25：适配器文件里的后端名全部在编译期守卫内");
        c.Check(totalHits == 0, "锚点 25：本层未编入任何后端 ⇒ 后端名命中数为 0");
        char msg[160];
        std::snprintf(msg, sizeof msg,
                      "锚点 25：层内 %zu 个源文件的后端名命中数 = %lld（非适配器文件 %lld，守卫外 %lld）",
                      all.size(), static_cast<long long>(totalHits),
                      static_cast<long long>(wrongFile), static_cast<long long>(illegalHits));
        std::printf("[SparseContract] %s\n", msg);
    }

    // ── 锚点 26：不转稠密（层内零 XmMatrixView）──
    {
        std::vector<fs::path> all = srcFiles;
        all.insert(all.end(), srcHeaders.begin(), srcHeaders.end());
        int64_t hits = 0;
        for (const auto& f : all) {
            std::string text;
            if (!ReadFile(f, text)) {
                continue;
            }
            hits += CountHits(text, "XmMatrixView");
        }
        c.Check(hits == 0, "锚点 26：层内源码对 XmMatrixView 的命中数为 0（稀疏归约不转稠密）");
        char msg[160];
        std::snprintf(msg, sizeof msg, "锚点 26：层内 %zu 个源文件对 XmMatrixView 的命中数 = %lld",
                      all.size(), static_cast<long long>(hits));
        std::printf("[SparseContract] %s\n", msg);
    }
}

/// 确定性：同一输入两次求解的报告逐项相同
void RunDeterminism(xmt::Case& c)
{
    XmSparseMatrix a = {};
    c.Status(MakeSquare(&a), XM_OK, "待求解方阵构造成功");
    const double rhs[2] = {5.0, 6.0};

    XmSparseProblem p    = {};
    p.structSize         = sizeof(XmSparseProblem);
    p.matrix             = &a;
    p.rhs                = rhs;

    XmSparseSolverOpts o = {};
    o.structSize         = sizeof(XmSparseSolverOpts);
    o.fillLimit          = 77;
    o.tolerance          = 1e-12;

    double      x1[2] = {0.0, 0.0};
    double      x2[2] = {0.0, 0.0};
    XmErrBound  e1   = {};
    XmErrBound  e2   = {};
    XmSparseSolveReport r1 = {};
    r1.structSize = sizeof(XmSparseSolveReport);
    r1.err        = &e1;
    XmSparseSolveReport r2 = {};
    r2.structSize = sizeof(XmSparseSolveReport);
    r2.err        = &e2;

    XmSparseSolverVtable vt = {};
    vt.structSize            = sizeof(XmSparseSolverVtable);
    vt.query                 = MockQuerySupported;
    vt.solve                 = MockSolveOkLyingResidual;

    c.Status(XmSparse_Solve(&vt, &p, &o, x1, &r1), XM_OK, "第一次求解成功");
    c.Status(XmSparse_Solve(&vt, &p, &o, x2, &r2), XM_OK, "第二次求解成功");
    c.Ulp("两次求解的解逐位相同", x1[0], x2[0], 0.0);
    c.Ulp("两次求解的残差逐位相同", r1.residualNorm, r2.residualNorm, 0.0);
    c.Check(r1.fillLimit == r2.fillLimit && r1.iterations == r2.iterations, "两次求解的报告逐项相同");
    XmSparse_MatrixFree(&a);
}

} /* namespace */

int XmTest_SparseContract_Run(void)
{
    xmt::Case c;
    RunStorageContract(c);
    RunAskOutParamContract(c);
    RunOrderingContract(c);
    RunGraphContract(c);
    RunGraphAllocFailureContract(c);
    RunPathContract(c);
    RunSolverContract(c);
    RunStatusContract(c);
    RunStructureDiscipline(c);
    RunDeterminism(c);
    return c.Report("SparseContract");
}
