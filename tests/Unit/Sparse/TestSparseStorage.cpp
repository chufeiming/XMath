/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSparseStorage.cpp
 *  模块:   tests/Unit/Sparse（L4 稀疏与图）/ storage（存储契约套件）
 *  职责:   索引宽度判据、格式互转往返、三通装配与两段式失败契约的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参照侧与被测侧异路**：装配的参照是**稠密数组按行主序扫描累加**
 *      （`Reference/SparseRef.h`），被测是"排序 + 去重 + 累加"；往返的参照是
 *      "逐元素重扫 CSR 结构"。两边**不是同一段逻辑的两次执行**。
 *
 *      **R2 参照侧自己先自校验**：`xmref::RefSelfCheck()` 用已知闭式答案
 *      （1+2=3、链式距离 2.5、负环必被检出、并查集分组、路径带宽下界 1、
 *      K3 带宽 2、拓扑序合法性）验证参照自身 ⇒ 参照坏了先红，而不是把被测判红
 *      （26 篇 A-041 / A-050 的事故教训）。
 *
 *      **R3 取值一律精确可表示**（整数与半整数）⇒ 参照与被测可以**逐位**比对，
 *      不需要"差不多相等"的容差 ⇒ 避免"求和顺序不同 ⇒ 末位差异 ⇒ 判据放宽"
 *      的循环（26 篇 A-040）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、Reference/SparseRef.h、XMath/Core/Mem.h、
 *           XMath/Sparse/Formats.h
 *  导出:   XmTest_SparseStorage_Run
 *  不变量: ① 失败路径不写任何出参；② XM_OVERFLOW 路径写需求数；
 *          ③ 转换不改变编号（非零元位置逐位相同）
 *  线程:   单线程（测试工具）；**不得并行**（`XmMem_SetAllocator` 是进程级写）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W4-L4-01：L4 稀疏与图层第一批 —— 存储契约套件）
 *      2026-10-22  rev2  `kSentinel` 归位：此前它是**声明后零使用**的死常量
 *                        （Clang `-Wunused-const-variable` + `-Werror` ⇒ **Clang
 *                        下整个库编译不过**，见 26 篇 A-077）⇒ 改为**守值数组**：
 *                        失败时目标 CSR 的**数据**不得被半写（既有断言只守了
 *                        结构 nnz）⇒ 覆盖面从"结构"扩到"数据"（22 篇 §3.1）
 *      2026-10-23  rev3  W28（公共承诺无背书）：补「`XmSparse_ConvertIndex` 是
 *                        **零分配**入口 ⇒ `XM_OOM` 不可达」的在册断言（注入
 *                        「任何分配都失败」的分配器 ⇒ 仍须 `XM_OK`；并用**确实会
 *                        分配**的 `XmSparse_IndexArrayAlloc` 作**注入生效的对照**，
 *                        防止"仍 XM_OK"退化成空断言）
 *============================================================================*/
#include "Framework/Case.h"

#include "Reference/SparseRef.h"

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"
#include "XMath/Sparse/Ordering.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>
#include <vector>

namespace {

/// 哨兵值（double）：用于验证"失败路径不写出参"（22 篇 §3.1）——
/// 守的是**值数组**：失败时目标矩阵的**数据**不得被半写
constexpr double kSentinel = -98765.4321;

/// 哨兵整数
constexpr int64_t kSentinelI64 = -777777;

/* ── 注入分配器（造"分配失败"的唯一手段） ──────────────────────────────────────
 * Core 的分配器**可注入**（`XmMem_SetAllocator`）⇒ 用它注入一个"任何分配都失败"
 * 的分配器即可把分配失败路径变成**可执行**的。
 * ⚠ **分配器是进程级写**（Core 盒式头：切换前须保证无存活内存）⇒ 本套件**不得
 *   并行**（`xmath_tests` 单进程串行跑套件 ⇒ 符合），且**必须还原** ⇒ 用 RAII
 *   守卫（不用裸 `if` ⇒ 断言失败时也不把失败分配器留在全局）。
 * ⚠ 策略开关放在**调用方的栈上**、经 `user` 传给分配器 ⇒ **无文件作用域可变状态**
 *   （22 篇 §5）。
 * ⚠ `XmMem_Alloc(size == 0)` 直接返回成功且不调分配器（Core 契约）⇒ 本注入器
 *   的 size == 0 分支只服务"释放"语义。
 */

/// 注入分配器的行为策略
struct AllocPolicy {
    bool   failAll;   ///< true = 任何分配都失败
    size_t failAbove; ///< > 此字节数的分配失败（`failAll` 为 false 时生效）
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，否则按策略放行 / 失败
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
        return nullptr; /* 分配失败 ⇒ XmMem_Alloc / XmMem_Realloc 返回 XM_OOM */
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原（`XmMem_SetAllocator` 是进程级写）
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
    AllocGuard& operator=(AllocGuard&) = delete;

private:
    AllocPolicy* policy_;
};

/// 出参的哨兵字节模式：`0xA5` ⇒ 与"全 0"可区分（能分辨"写了 0"与"根本没写"）
const unsigned char kSentinelByte = 0xA5u;

/// 把一块内存**逐字节**填成哨兵模式
void FillSentinel(void* dst, size_t bytes)
{
    std::memset(dst, static_cast<int>(kSentinelByte), bytes);
}

/// 两块内存是否逐字节相同
bool SameBytes(const void* a, const void* b, size_t bytes)
{
    return std::memcmp(a, b, bytes) == 0;
}

/// 参照用的稠密矩阵（测试内的最小工具）
struct RefMat {
    int64_t              rows = 0;
    int64_t              cols = 0;
    std::vector<int64_t> rowPtr;
    std::vector<int64_t> colIdx;
    std::vector<double>  values;
};

/// 随机生成一个 CSR（每行列索引严格升序且唯一）
RefMat MakeRandomCsr(xmref::RefRng& rng, int64_t rows, int64_t cols, int64_t density)
{
    RefMat m;
    m.rows = rows;
    m.cols = cols;
    m.rowPtr.push_back(0);
    std::vector<int64_t> colsInRow;
    for (int64_t r = 0; r < rows; ++r) {
        colsInRow.clear();
        for (int64_t c = 0; c < cols; ++c) {
            if (rng.Below(100) < density) {
                colsInRow.push_back(c);
            }
        }
        for (size_t k = 0; k < colsInRow.size(); ++k) {
            m.colIdx.push_back(colsInRow[k]);
            // 取值取精确可表示的整数/半整数 ⇒ 逐位可比
            m.values.push_back(static_cast<double>(rng.Below(9) - 4) + 0.5);
        }
        m.rowPtr.push_back(static_cast<int64_t>(m.colIdx.size()));
    }
    return m;
}

/// 把参照矩阵装进库内结构
XmStatus LoadCsr(const RefMat& m, XmIndexType type, XmSparseMatrix* out)
{
    XmStatus st = XmSparse_MatrixAlloc(out, XM_SPARSE_CSR, m.rows, m.cols,
                                        static_cast<int64_t>(m.colIdx.size()), type);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = XmSparse_MatrixAllocValues(out, static_cast<int64_t>(m.values.size()));
    if (!XM_SUCCEEDED(st)) {
        XmSparse_MatrixFree(out);
        return st;
    }
    for (int64_t r = 0; r <= m.rows; ++r) {
        const int64_t v = m.rowPtr[static_cast<size_t>(r)];
        if (type == XM_INDEX_I32) {
            static_cast<int32_t*>(out->rowPtr.data)[r] = static_cast<int32_t>(v);
        } else {
            static_cast<int64_t*>(out->rowPtr.data)[r] = v;
        }
    }
    for (size_t k = 0; k < m.colIdx.size(); ++k) {
        if (type == XM_INDEX_I32) {
            static_cast<int32_t*>(out->colIdx.data)[k] = static_cast<int32_t>(m.colIdx[k]);
        } else {
            static_cast<int64_t*>(out->colIdx.data)[k] = m.colIdx[k];
        }
        out->values[k] = m.values[k];
    }
    out->nnz    = static_cast<int64_t>(m.colIdx.size());
    out->sorted = 1;
    return XM_OK;
}

/// 取库内 CSR 的第 r 行的列索引区间
void RowRange(const XmSparseMatrix& m, int64_t r, int64_t* beg, int64_t* end)
{
    if (m.rowPtr.indexType == XM_INDEX_I32) {
        const int32_t* p = static_cast<const int32_t*>(m.rowPtr.data);
        *beg             = static_cast<int64_t>(p[r]);
        *end             = static_cast<int64_t>(p[r + 1]);
        return;
    }
    const int64_t* p = static_cast<const int64_t*>(m.rowPtr.data);
    *beg             = p[r];
    *end             = p[r + 1];
}

int64_t RowCol(const XmSparseMatrix& m, int64_t k)
{
    if (m.colIdx.indexType == XM_INDEX_I32) {
        return static_cast<int64_t>(static_cast<const int32_t*>(m.colIdx.data)[k]);
    }
    return static_cast<const int64_t*>(m.colIdx.data)[k];
}

/// 索引宽度判据：I32 的四项判据与留一格
void RunIndexContract(xmt::Case& c)
{
    XmIndexType type = XM_INDEX_I64;
    c.Status(XmSparse_IndexTypeFor(10, 10, 10, &type), XM_OK, "IndexTypeFor 成功");
    c.Check(type == XM_INDEX_I32, "小矩阵判为 I32（10/10/10 均 ≤ INT32_MAX−1）");

    type = XM_INDEX_I32;
    c.Status(XmSparse_IndexTypeFor(1, 1, 2147483646, &type), XM_OK, "IndexTypeFor 边界成功");
    c.Check(type == XM_INDEX_I32, "nnz = INT32_MAX−1 仍判为 I32（留一格）");

    type = XM_INDEX_I32;
    c.Status(XmSparse_IndexTypeFor(1, 1, 2147483647, &type), XM_OK, "IndexTypeFor 超界成功");
    c.Check(type == XM_INDEX_I64, "nnz = INT32_MAX 判为 I64（超留一格）");

    type = XM_INDEX_I32;
    c.Status(XmSparse_IndexTypeFor(2147483647, 1, 1, &type), XM_OK, "IndexTypeFor 行数边界成功");
    c.Check(type == XM_INDEX_I64, "rows = INT32_MAX 判为 I64（行指针长度 rows+1 越界）");

    // 负维度 ⇒ 坏参数
    type = XM_INDEX_I32;
    c.Status(XmSparse_IndexTypeFor(-1, 1, 1, &type), XM_BAD_PARAM, "负行数判坏参数");
    c.Status(XmSparse_IndexTypeFor(1, 1, 1, nullptr), XM_BAD_PARAM, "空出参判坏参数");

    // I32 结构里出现 INT32_MAX 的行指针 ⇒ XM_BAD_PARAM（不是静默截断）
    {
        XmSparseMatrix m = {};
        m.structSize = sizeof(XmSparseMatrix);
        m.kind       = XM_SPARSE_CSR;
        m.rows       = 2;
        m.cols       = 2;
        m.nnz        = 1;
        XmIndexArray ptr = {};
        ptr.indexType = XM_INDEX_I32;
        ptr.count     = 3;
        ptr.owned     = 0;
        XmIndexArray idx = {};
        idx.indexType = XM_INDEX_I32;
        idx.count     = 1;
        idx.owned     = 0;
        int32_t* pbuf  = nullptr;
        int32_t* ibuf  = nullptr;
        void*    praw  = nullptr;
        void*    iraw  = nullptr;
        c.Status(XmMem_Alloc(sizeof(int32_t) * 3, &praw), XM_OK, "行指针缓冲分配成功");
        c.Status(XmMem_Alloc(sizeof(int32_t), &iraw), XM_OK, "索引缓冲分配成功");
        pbuf = static_cast<int32_t*>(praw);
        ibuf = static_cast<int32_t*>(iraw);
        pbuf[0] = 0;
        pbuf[1] = 2147483647;   // INT32_MAX：越界
        pbuf[2] = 1;
        ibuf[0] = 0;
        ptr.data = pbuf;
        idx.data = ibuf;
        m.rowPtr = ptr;
        m.colIdx = idx;
        c.Status(XmSparse_ValidateMatrix(&m), XM_BAD_PARAM, "I32 行指针含 INT32_MAX 判坏参数");
        XmMem_Free(pbuf);
        XmMem_Free(ibuf);
    }

    // I64 → I32 的溢出转换：目标数组**不被部分写入**
    {
        XmIndexArray src = {};
        src.indexType = XM_INDEX_I64;
        src.count     = 3;
        src.owned     = 0;
        int64_t* sbuf  = nullptr;
        void*    sraw  = nullptr;
        c.Status(XmMem_Alloc(sizeof(int64_t) * 3, &sraw), XM_OK, "源索引缓冲分配成功");
        sbuf = static_cast<int64_t*>(sraw);
        sbuf[0] = 1;
        sbuf[1] = 2147483648;   // > INT32_MAX − 1
        sbuf[2] = 7;
        src.data = sbuf;

        XmIndexArray dst = {};
        c.Status(XmSparse_IndexArrayAlloc(&dst, 3, XM_INDEX_I32), XM_OK, "目标索引数组分配成功");
        int32_t* dbuf = static_cast<int32_t*>(dst.data);
        for (int64_t i = 0; i < 3; ++i) {
            dbuf[i] = -12345;   // 预置哨兵
        }
        c.Status(XmSparse_ConvertIndex(&src, &dst, XM_INDEX_I32), XM_BAD_PARAM,
                 "I64→I32 溢出判坏参数");
        bool untouched = true;
        for (int64_t i = 0; i < 3; ++i) {
            if (dbuf[i] != -12345) {
                untouched = false;
            }
        }
        c.Check(untouched, "I64→I32 溢出时目标数组不被部分写入");
        XmSparse_IndexArrayFree(&dst);
        XmMem_Free(sbuf);
    }
}

/// `XmSparse_ConvertIndex` 是**零分配**入口 ⇒ `XM_OOM` 不可达（公共面不承诺该码）
/// @note 公共头的 `@retval` 集合里**没有** `XM_OOM`（W28 撤承诺）⇒ 这条断言
///       把"该码不可达"变成**可执行的证伪器**：一旦实现改成会分配（或引入任何
///       分配失败路径），注入失败分配器后它就不再是 `XM_OK` ⇒ 断言转红。
/// @note **必须有"注入确实生效"的对照**：否则"仍 XM_OK"可能只是注入没生效的空
///       断言 ⇒ 用**确实会分配**的 `XmSparse_IndexArrayAlloc` 作对照（同一次注入
///       下它必须 `XM_OOM`）。
void RunConvertIndexNoAlloc(xmt::Case& c)
{
    /* 基线：默认分配器下转换成功且逐元素正确（读数本身也要可信） */
    int64_t sbuf[4] = {0, 3, 7, 11};
    int32_t dbuf[4] = {0, 0, 0, 0};

    XmIndexArray src = {};
    src.data      = sbuf;
    src.indexType = XM_INDEX_I64;
    src.count     = 4;
    src.owned     = 0;

    XmIndexArray dst = {};
    dst.data      = dbuf;
    dst.indexType = XM_INDEX_I32;
    dst.count     = 4;
    dst.owned     = 0;

    c.Status(XmSparse_ConvertIndex(&src, &dst, XM_INDEX_I32), XM_OK,
             "ConvertIndex 基线：默认分配器下转换成功");
    bool baseSame = true;
    for (int64_t i = 0; i < 4; ++i) {
        if (dbuf[i] != static_cast<int32_t>(sbuf[i])) {
            baseSame = false;
        }
    }
    c.Check(baseSame, "ConvertIndex 基线：目标元素逐个等于源元素");

    /* 注入「任何分配都失败」的分配器 ⇒ 零分配入口不受影响 */
    {
        AllocPolicy policy{true, static_cast<size_t>(-1)};
        AllocGuard guard(policy);

        /* 对照：确实会分配的入口在同一次注入下必须失败 ⇒ 证明注入**生效** */
        XmIndexArray probe = {};
        FillSentinel(&probe, sizeof probe);
        unsigned char probeSnap[sizeof(XmIndexArray)];
        std::memcpy(probeSnap, &probe, sizeof probeSnap);
        c.Status(XmSparse_IndexArrayAlloc(&probe, 4, XM_INDEX_I32), XM_OOM,
                 "注入对照：会分配的 IndexArrayAlloc 在失败分配器下返回 XM_OOM");
        c.Check(SameBytes(probeSnap, &probe, sizeof probeSnap),
                "注入对照：XM_OOM 时 IndexArrayAlloc 逐字节未被改动");

        /* 零分配入口：仍须 XM_OK（**不是** XM_OOM） */
        for (int64_t i = 0; i < 4; ++i) {
            dbuf[i] = -4321;   /* 预置哨兵：证明转换真的写了目标 */
        }
        const XmStatus st = XmSparse_ConvertIndex(&src, &dst, XM_INDEX_I32);
        c.Status(st, XM_OK, "分配失败 ⇒ ConvertIndex 仍返回 XM_OK（零分配入口）");
        c.Check(st != XM_OOM, "分配失败 ⇒ ConvertIndex 不返回 XM_OOM（该码不可达）");
        bool same = true;
        for (int64_t i = 0; i < 4; ++i) {
            if (dbuf[i] != static_cast<int32_t>(sbuf[i])) {
                same = false;
            }
        }
        c.Check(same, "分配失败 ⇒ ConvertIndex 仍完成逐元素转换（读数正确）");
    }

    /* 还原后行为复原（证明失败确由注入造成，不是别的东西） */
    for (int64_t i = 0; i < 4; ++i) {
        dbuf[i] = -4321;
    }
    c.Status(XmSparse_ConvertIndex(&src, &dst, XM_INDEX_I32), XM_OK,
             "还原分配器后 ConvertIndex 仍返回 XM_OK");
    bool restored = true;
    for (int64_t i = 0; i < 4; ++i) {
        if (dbuf[i] != static_cast<int32_t>(sbuf[i])) {
            restored = false;
        }
    }
    c.Check(restored, "还原分配器后 ConvertIndex 的读数与注入时逐位相同");
}

/// CSR ⇄ CSC 往返：非零元集合与值逐位相同（08 篇 §6 锚点 6）
void RunRoundTrip(xmt::Case& c)
{
    xmref::RefRng rng(20261021);
    int failures = 0;
    int64_t totalNnz = 0;
    for (int k = 0; k < 1000; ++k) {
        const int64_t rows = 1 + rng.Below(8);
        const int64_t cols = 1 + rng.Below(8);
        const RefMat m = MakeRandomCsr(rng, rows, cols, 35);
        XmSparseMatrix csr = {};
        if (!XM_SUCCEEDED(LoadCsr(m, XM_INDEX_I64, &csr))) {
            ++failures;
            continue;
        }
        XmSparseMatrix csc = {};
        XmStatus st = XmSparse_MatrixAlloc(&csc, XM_SPARSE_CSC, rows, cols,
                                            static_cast<int64_t>(m.colIdx.size()), XM_INDEX_I64);
        if (XM_SUCCEEDED(st)) {
            st = XmSparse_MatrixAllocValues(&csc, static_cast<int64_t>(m.values.size()));
        }
        int64_t written = 0;
        if (XM_SUCCEEDED(st)) {
            st = XmSparse_Convert(&csr, &csc, &written);
        }
        XmSparseMatrix back = {};
        if (XM_SUCCEEDED(st)) {
            st = XmSparse_MatrixAlloc(&back, XM_SPARSE_CSR, rows, cols,
                                      static_cast<int64_t>(m.colIdx.size()), XM_INDEX_I64);
        }
        if (XM_SUCCEEDED(st)) {
            st = XmSparse_MatrixAllocValues(&back, static_cast<int64_t>(m.values.size()));
        }
        int64_t written2 = 0;
        if (XM_SUCCEEDED(st)) {
            st = XmSparse_Convert(&csc, &back, &written2);
        }
        if (!XM_SUCCEEDED(st)) {
            ++failures;
        } else {
            // 逐元素比对（位置 + 值逐位）
            bool same = (back.nnz == csr.nnz);
            for (int64_t r = 0; same && (r < rows); ++r) {
                int64_t b0 = 0;
                int64_t e0 = 0;
                RowRange(csr, r, &b0, &e0);
                int64_t b1 = 0;
                int64_t e1 = 0;
                RowRange(back, r, &b1, &e1);
                if ((e0 - b0) != (e1 - b1)) {
                    same = false;
                    break;
                }
                for (int64_t t = 0; t < (e0 - b0); ++t) {
                    if (RowCol(csr, b0 + t) != RowCol(back, b1 + t)) {
                        same = false;
                        break;
                    }
                    if (csr.values[b0 + t] != back.values[b1 + t]) {
                        same = false;
                        break;
                    }
                }
            }
            if (!same) {
                ++failures;
            }
            totalNnz += csr.nnz;
        }
        XmSparse_MatrixFree(&csr);
        XmSparse_MatrixFree(&csc);
        XmSparse_MatrixFree(&back);
    }
    char msg[160];
    std::snprintf(msg, sizeof msg,
                  "1000 组随机 CSR 的 CSC 往返逐元素相等（失败 %d 组；累计非零元 %lld 个）",
                  failures, static_cast<long long>(totalNnz));
    std::printf("[SparseStorage] %s\n", msg);
    c.Check(failures == 0, msg);
}

/// 三通装配：与稠密参照逐元素相等 + 幂等（08 篇 §6 锚点 4 / 5）
void RunAssemble(xmt::Case& c)
{
    xmref::RefRng rng(777333);
    int failures   = 0;
    int idemFails  = 0;
    int64_t totalEntries = 0;
    for (int k = 0; k < 1000; ++k) {
        const int64_t rows = 1 + rng.Below(8);
        const int64_t cols = 1 + rng.Below(8);
        const int64_t nEntries = rng.Below(13);
        XmSparseCoo coo = {};
        c.Status(XmSparse_CooAlloc(&coo, nEntries, XM_INDEX_I64), XM_OK, "COO 分配成功");
        c.Status(XmSparse_CooAllocValues(&coo, nEntries), XM_OK, "COO 值数组分配成功");
        int64_t* ri = static_cast<int64_t*>(coo.rowIdx.data);
        int64_t* ci = static_cast<int64_t*>(coo.colIdx.data);
        std::vector<int64_t> rref;
        std::vector<int64_t> cref;
        std::vector<double> vref;
        for (int64_t e = 0; e < nEntries; ++e) {
            const int64_t r = rng.Below(rows);
            const int64_t cc = rng.Below(cols);
            ri[e]            = r;
            ci[e]            = cc;
            coo.values[e]    = static_cast<double>(rng.Below(7) - 3) + 0.5;
            rref.push_back(r);
            cref.push_back(cc);
            vref.push_back(coo.values[e]);
        }
        // 参照：稠密累加 + 出现位置集合
        std::vector<double> dense;
        xmref::RefAccumulateDense(rref, cref, vref, rows, cols, dense);
        std::set<std::pair<int64_t, int64_t> > seen;
        for (int64_t e = 0; e < nEntries; ++e) {
            seen.insert(std::make_pair(rref[static_cast<size_t>(e)], cref[static_cast<size_t>(e)]));
        }
        const int64_t required = static_cast<int64_t>(seen.size());

        XmSparseMatrix csr = {};
        XmStatus st = XmSparse_MatrixAlloc(&csr, XM_SPARSE_CSR, rows, cols, required, XM_INDEX_I64);
        if (XM_SUCCEEDED(st)) {
            st = XmSparse_MatrixAllocValues(&csr, required);
        }
        int64_t written = 0;
        if (XM_SUCCEEDED(st)) {
            st = XmSparse_Assemble(&coo, rows, cols, &csr, &written);
        }
        if (!XM_SUCCEEDED(st) || (written != required)) {
            ++failures;
        } else {
            // 逐元素比对：每个出现位置的列索引与累加值
            bool same = true;
            for (int64_t r = 0; same && (r < rows); ++r) {
                int64_t b = 0;
                int64_t e = 0;
                RowRange(csr, r, &b, &e);
                std::vector<int64_t> got;
                for (int64_t t = b; t < e; ++t) {
                    got.push_back(RowCol(csr, t));
                }
                std::vector<int64_t> want;
                for (int64_t cc = 0; cc < cols; ++cc) {
                    if (seen.count(std::make_pair(r, cc)) != 0) {
                        want.push_back(cc);
                    }
                }
                if (got != want) {
                    same = false;
                    break;
                }
                for (size_t t = 0; t < want.size(); ++t) {
                    const double wantVal = dense[static_cast<size_t>(r * cols + want[t])];
                    if (csr.values[b + static_cast<int64_t>(t)] != wantVal) {
                        same = false;
                        break;
                    }
                }
            }
            if (!same) {
                ++failures;
            }
        }
        // 幂等：同一 COO 装配两次 ⇒ 逐位相同
        XmSparseMatrix csr2 = {};
        if (XM_SUCCEEDED(XmSparse_MatrixAlloc(&csr2, XM_SPARSE_CSR, rows, cols, required,
                                               XM_INDEX_I64))) {
            XmSparse_MatrixAllocValues(&csr2, required);
            int64_t w2 = 0;
            if (!XM_SUCCEEDED(XmSparse_Assemble(&coo, rows, cols, &csr2, &w2))) {
                ++idemFails;
            } else {
                for (int64_t t = 0; t < required; ++t) {
                    if (csr.values[t] != csr2.values[t]) {
                        ++idemFails;
                        break;
                    }
                }
            }
        } else {
            ++idemFails;
        }
        totalEntries += nEntries;
        XmSparse_MatrixFree(&csr);
        XmSparse_MatrixFree(&csr2);
        XmSparse_CooFree(&coo);
    }
    char msg[200];
    std::snprintf(msg, sizeof msg,
                  "1000 组随机 COO 装配后与稠密参照逐元素相等（失败 %d 组；累计条目 %lld 条）",
                  failures, static_cast<long long>(totalEntries));
    std::printf("[SparseStorage] %s\n", msg);
    c.Check(failures == 0, msg);
    std::snprintf(msg, sizeof msg, "同一 COO 连续装配两次结果逐位相同（失败 %d 组）", idemFails);
    std::printf("[SparseStorage] %s\n", msg);
    c.Check(idemFails == 0, msg);
}

/// COO 索引越界 ⇒ 坏参数，且不产生半成品 CSR（08 篇 §6 锚点 7）
void RunCooOutOfRange(xmt::Case& c)
{
    XmSparseCoo coo = {};
    c.Status(XmSparse_CooAlloc(&coo, 2, XM_INDEX_I64), XM_OK, "COO 分配成功");
    c.Status(XmSparse_CooAllocValues(&coo, 2), XM_OK, "COO 值数组分配成功");
    int64_t* ri = static_cast<int64_t*>(coo.rowIdx.data);
    int64_t* ci = static_cast<int64_t*>(coo.colIdx.data);
    ri[0]        = 0;
    ci[0]        = 0;
    ri[1]        = 1;
    ci[1]        = 5;   // 列索引越界（cols = 2）
    coo.values[0] = 1.0;
    coo.values[1] = 1.0;

    XmSparseMatrix csr = {};
    c.Status(XmSparse_MatrixAlloc(&csr, XM_SPARSE_CSR, 2, 2, 4, XM_INDEX_I64), XM_OK,
             "目标 CSR 分配成功");
    c.Status(XmSparse_MatrixAllocValues(&csr, 4), XM_OK, "目标值数组分配成功");
    /* 哨兵布在**值数组**上（22 篇 §3.1）：失败时目标 CSR 不得被半写 ——
     * 既有断言只守了**结构**（nnz），**数据**（values）必须同样守住。 */
    csr.values[0] = kSentinel;
    int64_t written = kSentinelI64;
    c.Status(XmSparse_Assemble(&coo, 2, 2, &csr, &written), XM_BAD_PARAM, "COO 列索引越界判坏参数");
    c.Check(written == kSentinelI64, "失败时不写需求数出参（只有 XM_OVERFLOW 写）");
    c.Check(csr.nnz == 4, "失败时目标 CSR 保持原值（未半写）");
    c.Check(csr.values[0] == kSentinel, "失败时目标 CSR 的值数组未被半写");

    // 负行索引同样判坏参数
    ri[1] = -1;
    int64_t w2 = kSentinelI64;
    c.Status(XmSparse_Assemble(&coo, 2, 2, &csr, &w2), XM_BAD_PARAM, "COO 负行索引判坏参数");
    c.Check(w2 == kSentinelI64, "负行索引失败时不写出参");
    XmSparse_MatrixFree(&csr);
    XmSparse_CooFree(&coo);
}

/// 两段式契约：XM_OVERFLOW 写需求数；其余失败一律不写
void RunTwoStage(xmt::Case& c)
{
    xmref::RefRng rng(4242);
    const RefMat m = MakeRandomCsr(rng, 6, 6, 50);
    XmSparseMatrix csr = {};
    c.Status(LoadCsr(m, XM_INDEX_I64, &csr), XM_OK, "源 CSR 装载成功");
    const int64_t nnz = csr.nnz;

    // 容量不足 ⇒ XM_OVERFLOW 且写需求数
    XmSparseMatrix small = {};
    c.Status(XmSparse_MatrixAlloc(&small, XM_SPARSE_CSC, 6, 6, nnz - 1, XM_INDEX_I64), XM_OK,
             "容量不足的目标分配成功");
    c.Status(XmSparse_MatrixAllocValues(&small, nnz - 1), XM_OK, "容量不足的值数组分配成功");
    int64_t written = kSentinelI64;
    c.Status(XmSparse_Convert(&csr, &small, &written), XM_OVERFLOW, "容量不足判溢出");
    c.Check(written == nnz, "XM_OVERFLOW 写需求数（等于源的非零元个数）");
    XmSparse_MatrixFree(&small);

    // 其它失败不写需求数
    XmSparseMatrix bad = {};
    c.Status(XmSparse_MatrixAlloc(&bad, XM_SPARSE_CSR, 6, 6, nnz, XM_INDEX_I64), XM_OK,
             "同格式目标分配成功");
    c.Status(XmSparse_MatrixAllocValues(&bad, nnz), XM_OK, "同格式目标值数组分配成功");
    written = kSentinelI64;
    c.Status(XmSparse_Convert(&csr, &bad, &written), XM_BAD_PARAM, "同格式转换判坏参数");
    c.Check(written == kSentinelI64, "XM_BAD_PARAM 不写需求数出参");
    XmSparse_MatrixFree(&bad);

    // 询问段：需求数守恒
    int64_t reqNnz  = 0;
    int64_t reqByte = 0;
    c.Status(XmSparse_ConvertAsk(&csr, XM_SPARSE_CSC, &reqNnz, &reqByte), XM_OK, "转换需求查询成功");
    c.Check(reqNnz == nnz, "转换需求数 = 源的非零元个数（守恒）");
    c.Check(reqByte > 0, "转换需求字节数 > 0");
    XmSparse_MatrixFree(&csr);
}

/// 负路径：空指针 / 结构不匹配 ⇒ 坏参数且不写出参
void RunNegPath(xmt::Case& c)
{
    c.Status(XmSparse_IndexTypeFor(1, 1, 1, nullptr), XM_BAD_PARAM, "空出参判坏参数");
    c.Status(XmSparse_IndexArrayAlloc(nullptr, 1, XM_INDEX_I32), XM_BAD_PARAM, "空索引数组判坏参数");
    XmIndexArray arr = {};
    c.Status(XmSparse_IndexArrayAlloc(&arr, -1, XM_INDEX_I32), XM_BAD_PARAM, "负元素个数判坏参数");
    c.Status(XmSparse_MatrixAlloc(nullptr, XM_SPARSE_CSR, 1, 1, 1, XM_INDEX_I32), XM_BAD_PARAM,
             "空矩阵判坏参数");
    XmSparseMatrix m = {};
    c.Status(XmSparse_MatrixAlloc(&m, XM_SPARSE_COO, 1, 1, 1, XM_INDEX_I32), XM_BAD_PARAM,
             "COO 走 MatrixAlloc 判坏参数");
    c.Status(XmSparse_MatrixAlloc(&m, XM_SPARSE_BAND, 1, 1, 1, XM_INDEX_I32), XM_UNSUPPORTED,
             "带状本批未实现判不支持");
    c.Status(XmSparse_MatrixAlloc(&m, XM_SPARSE_BSR, 1, 1, 1, XM_INDEX_I32), XM_UNSUPPORTED,
             "块稀疏本批未实现判不支持");
    c.Status(XmSparse_ValidateMatrix(nullptr), XM_BAD_PARAM, "空矩阵校验判坏参数");
    c.Status(XmSparse_ValidateMatrix(&m), XM_BAD_PARAM, "未填充矩阵（structSize = 0）校验判坏参数");
    XmSparse_IndexArrayFree(nullptr);
    XmSparse_MatrixFree(nullptr);
    XmSparse_CooFree(nullptr);
}

/// 确定性：同一输入两次装配逐位相同
void RunDeterminism(xmt::Case& c)
{
    xmref::RefRng rng(99);
    const RefMat m = MakeRandomCsr(rng, 10, 10, 40);
    XmSparseMatrix a1 = {};
    XmSparseMatrix a2 = {};
    c.Status(LoadCsr(m, XM_INDEX_I64, &a1), XM_OK, "第一次装载成功");
    c.Status(LoadCsr(m, XM_INDEX_I64, &a2), XM_OK, "第二次装载成功");
    bool same = (a1.nnz == a2.nnz);
    for (int64_t t = 0; same && (t < a1.nnz); ++t) {
        if (a1.values[t] != a2.values[t]) {
            same = false;
        }
    }
    c.Check(same, "同一输入两次装载逐位相同");
    XmSparse_MatrixFree(&a1);
    XmSparse_MatrixFree(&a2);
}

/// 取 CSR 的第 k 个非零元所属的行号（按行指针定位）
int64_t RowOfEntry(const int64_t* rowPtr, int64_t rows, int64_t k)
{
    int64_t r = 0;
    while ((r < (rows - 1)) && (rowPtr[r + 1] <= k)) {
        ++r;
    }
    return r;
}

/// CSC 里是否存在条目 (列 = col、行 = row、值 = value)
bool CscHasEntry(const XmSparseMatrix& csc, int64_t col, int64_t row, double value)
{
    const int64_t* ptr = static_cast<const int64_t*>(csc.rowPtr.data);
    const int64_t* idx = static_cast<const int64_t*>(csc.colIdx.data);
    for (int64_t t = ptr[col]; t < ptr[col + 1]; ++t) {
        if (idx[t] == row) {
            return (csc.values[t] == value);
        }
    }
    return false;
}

/// 手工构造的"金标准"小矩阵：索引与数值逐项对照（**不依赖随机、不依赖参照实现**）
///
/// 4 行 4 列的方阵，手写布局：
///   行 0：列 0（值 1.5）、列 3（值 −2.25）
///   行 1：列 1（值 3.0）
///   行 2：列 2（值 0.5）
///   行 3：列 0（值 −4.0）
/// ⇒ rowPtr = [0,2,3,4,5]，colIdx = [0,3,1,2,0]，values = [1.5,−2.25,3.0,0.5,−4.0]
/// 半带宽 = max |r−c| = 3（由 (0,3) 与 (3,0) 决定）。
/// **取方阵**：`XmSparse_Bandwidth` 只接受方阵（行/列号必须同属一个顶点集）。
void RunGoldenMatrix(xmt::Case& c)
{
    const int64_t kRows = 4;
    const int64_t kCols = 4;
    const int64_t kNnz  = 5;
    const int64_t kRowPtr[5] = {0, 2, 3, 4, 5};
    const int64_t kColIdx[5] = {0, 3, 1, 2, 0};
    const double  kValues[5] = {1.5, -2.25, 3.0, 0.5, -4.0};

    XmSparseMatrix a = {};
    c.Status(XmSparse_MatrixAlloc(&a, XM_SPARSE_CSR, kRows, kCols, kNnz, XM_INDEX_I64), XM_OK,
             "金标准矩阵分配成功");
    c.Status(XmSparse_MatrixAllocValues(&a, kNnz), XM_OK, "金标准矩阵值数组分配成功");
    for (int64_t r = 0; r <= kRows; ++r) {
        static_cast<int64_t*>(a.rowPtr.data)[r] = kRowPtr[r];
    }
    for (int64_t k = 0; k < kNnz; ++k) {
        static_cast<int64_t*>(a.colIdx.data)[k] = kColIdx[k];
        a.values[k] = kValues[k];
    }
    a.nnz    = kNnz;
    a.sorted = 1;

    /* ① 手工构造的结构必须被校验器接受 */
    c.Status(XmSparse_ValidateMatrix(&a), XM_OK, "金标准矩阵结构合法");

    /* ② 带宽 = 手算值 3（独立于实现的度量：调用方可自己核对任何置换） */
    int64_t bw = 0;
    c.Status(XmSparse_Bandwidth(&a, nullptr, &bw), XM_OK, "金标准矩阵带宽计算成功");
    c.Check(bw == 3, "金标准矩阵的半带宽 = 3（手算 max|r−c|：(0,3)）");

    /* ③ CSR → COO：逐项对照手写的 (行, 列, 值) 三元组（**正向路径**此前无断言锚） */
    {
        XmSparseCoo coo = {};
        c.Status(XmSparse_CooAlloc(&coo, kNnz, XM_INDEX_I64), XM_OK, "金标准 COO 分配成功");
        c.Status(XmSparse_CooAllocValues(&coo, kNnz), XM_OK, "金标准 COO 值数组分配成功");
        int64_t written = kSentinelI64;
        c.Status(XmSparse_CsrToCoo(&a, &coo, &written), XM_OK, "CSR → COO 转换成功");
        c.Check(written == kNnz, "CSR → COO 的条目数 = 5");
        const int64_t* ri = static_cast<const int64_t*>(coo.rowIdx.data);
        const int64_t* ci = static_cast<const int64_t*>(coo.colIdx.data);
        bool same = true;
        for (int64_t k = 0; k < kNnz; ++k) {
            /* COO 保持行优先序 ⇒ 第 k 项就是 CSR 的第 k 项（行, 列, 值） */
            const int64_t wantRow = RowOfEntry(kRowPtr, kRows, k);
            if ((ri[k] != wantRow) || (ci[k] != kColIdx[k]) || (coo.values[k] != kValues[k])) {
                same = false;
            }
        }
        c.Check(same, "CSR → COO 逐项对照手写的 (行, 列, 值) 三元组（行优先序）");
        c.Check(coo.nnz == kNnz, "CSR → COO 后 COO 的条目数 = 5");

        /* ④ COO → CSR 往返：装配结果与原 CSR **逐位相同**（索引 + 数值） */
        int64_t reqNnz  = kSentinelI64;
        int64_t reqByte = kSentinelI64;
        c.Status(XmSparse_AssembleAsk(&coo, kRows, kCols, &reqNnz, &reqByte), XM_OK,
                 "装配需求查询成功");
        c.Check(reqNnz == kNnz, "装配需求数 = 去重后的非零元个数（= 5）");
        c.Check(reqByte > 0, "装配需求字节数 > 0");
        {
            XmSparseMatrix back = {};
            c.Status(XmSparse_MatrixAlloc(&back, XM_SPARSE_CSR, kRows, kCols, reqNnz, XM_INDEX_I64),
                     XM_OK, "往返目标 CSR 分配成功");
            c.Status(XmSparse_MatrixAllocValues(&back, reqNnz), XM_OK, "往返目标值数组分配成功");
            int64_t w = kSentinelI64;
            c.Status(XmSparse_Assemble(&coo, kRows, kCols, &back, &w), XM_OK, "COO → CSR 装配成功");
            c.Check(w == reqNnz, "装配实际写入数 = 询问段给出的需求数（两段式一致）");
            bool ident = (back.nnz == a.nnz);
            for (int64_t r = 0; ident && (r <= kRows); ++r) {
                if (static_cast<const int64_t*>(back.rowPtr.data)[r] != kRowPtr[r]) {
                    ident = false;
                }
            }
            for (int64_t k = 0; ident && (k < kNnz); ++k) {
                if ((static_cast<const int64_t*>(back.colIdx.data)[k] != kColIdx[k]) ||
                    (back.values[k] != kValues[k])) {
                    ident = false;
                }
            }
            c.Check(ident, "COO → CSR 往返 ⇒ 行指针 / 列索引 / 数值逐位相同");
            XmSparse_MatrixFree(&back);
        }
        XmSparse_CooFree(&coo);
    }

    /* ⑤ 转换**不改变编号**：CSR 的 (r, c, v) 必须出现在 CSC 的 (c, r, v) 上 */
    {
        int64_t reqNnz = 0;
        c.Status(XmSparse_ConvertAsk(&a, XM_SPARSE_CSC, &reqNnz, nullptr), XM_OK,
                 "转换需求查询成功（字节数可空）");
        c.Check(reqNnz == kNnz, "转换需求数守恒（= 5）");
        XmSparseMatrix csc = {};
        c.Status(XmSparse_MatrixAlloc(&csc, XM_SPARSE_CSC, kRows, kCols, reqNnz, XM_INDEX_I64), XM_OK,
                 "CSC 目标分配成功");
        c.Status(XmSparse_MatrixAllocValues(&csc, reqNnz), XM_OK, "CSC 目标值数组分配成功");
        int64_t written = kSentinelI64;
        c.Status(XmSparse_Convert(&a, &csc, &written), XM_OK, "CSR → CSC 转换成功");
        c.Check(written == kNnz, "CSR → CSC 写入数 = 5");
        bool sameNumbering = true;
        for (int64_t k = 0; k < kNnz; ++k) {
            /* 源的第 k 项是 (行 r, 列 c)；CSC 里它必须出现在"列 c、行 r"的位置 */
            const int64_t r = RowOfEntry(kRowPtr, kRows, k);
            const int64_t col = kColIdx[k];
            if (!CscHasEntry(csc, col, r, kValues[k])) {
                sameNumbering = false;
            }
        }
        c.Check(sameNumbering, "CSR → CSC 不改变编号：(r,c,v) 逐项出现在 (c,r,v)");
        XmSparse_MatrixFree(&csc);
    }
    XmSparse_MatrixFree(&a);

    /* ⑥ **非方阵**（3 行 5 列）的转换同样不得改变编号 */
    {
        const int64_t rN = 3;
        const int64_t cN = 5;
        const int64_t rRowPtr[4] = {0, 2, 3, 5};
        const int64_t rColIdx[5] = {0, 3, 1, 2, 4};
        const double  rValues[5] = {1.5, -2.25, 3.0, 0.5, -4.0};
        XmSparseMatrix rect = {};
        c.Status(XmSparse_MatrixAlloc(&rect, XM_SPARSE_CSR, rN, cN, 5, XM_INDEX_I64), XM_OK,
                 "非方阵 CSR 分配成功");
        c.Status(XmSparse_MatrixAllocValues(&rect, 5), XM_OK, "非方阵值数组分配成功");
        for (int64_t r = 0; r <= rN; ++r) {
            static_cast<int64_t*>(rect.rowPtr.data)[r] = rRowPtr[r];
        }
        for (int64_t k = 0; k < 5; ++k) {
            static_cast<int64_t*>(rect.colIdx.data)[k] = rColIdx[k];
            rect.values[k] = rValues[k];
        }
        rect.nnz    = 5;
        rect.sorted = 1;
        XmSparseMatrix rcsc = {};
        c.Status(XmSparse_MatrixAlloc(&rcsc, XM_SPARSE_CSC, rN, cN, 5, XM_INDEX_I64), XM_OK,
                 "非方阵 CSC 目标分配成功");
        c.Status(XmSparse_MatrixAllocValues(&rcsc, 5), XM_OK, "非方阵 CSC 值数组分配成功");
        int64_t w = kSentinelI64;
        c.Status(XmSparse_Convert(&rect, &rcsc, &w), XM_OK, "非方阵 CSR → CSC 转换成功");
        c.Check(w == 5, "非方阵 CSR → CSC 写入数 = 5");
        bool rectSame = true;
        for (int64_t k = 0; k < 5; ++k) {
            const int64_t r = RowOfEntry(rRowPtr, rN, k);
            if (!CscHasEntry(rcsc, rColIdx[k], r, rValues[k])) {
                rectSame = false;
            }
        }
        c.Check(rectSame, "非方阵 CSR → CSC 同样不改变编号");
        XmSparse_MatrixFree(&rcsc);
        XmSparse_MatrixFree(&rect);
    }
}

/// 装配需求查询（两段式第一段）的断言锚
void RunAssembleAsk(xmt::Case& c)
{
    /* COO 含重复项：(0,0)×3 + (1,2)×2 + (0,0) 再一次 ⇒ 去重后 2 个非零元 */
    XmSparseCoo coo = {};
    c.Status(XmSparse_CooAlloc(&coo, 5, XM_INDEX_I64), XM_OK, "含重复项的 COO 分配成功");
    c.Status(XmSparse_CooAllocValues(&coo, 5), XM_OK, "含重复项的 COO 值数组分配成功");
    int64_t* ri = static_cast<int64_t*>(coo.rowIdx.data);
    int64_t* ci = static_cast<int64_t*>(coo.colIdx.data);
    ri[0] = 0; ci[0] = 0; coo.values[0] = 1.0;
    ri[1] = 0; ci[1] = 0; coo.values[1] = 2.0;
    ri[2] = 1; ci[2] = 2; coo.values[2] = 4.0;
    ri[3] = 0; ci[3] = 0; coo.values[3] = 3.0;
    ri[4] = 1; ci[4] = 2; coo.values[4] = 5.0;

    int64_t reqNnz  = kSentinelI64;
    int64_t reqByte = kSentinelI64;
    c.Status(XmSparse_AssembleAsk(&coo, 2, 3, &reqNnz, &reqByte), XM_OK, "装配需求查询成功");
    c.Check(reqNnz == 2, "装配需求数 = 去重后的 (行,列) 组数（= 2，不是条目数 5）");
    c.Check(reqByte > 0, "装配需求字节数 > 0");

    /* 两段式一致：询问给出的需求数 = 实际装配写入的条目数 */
    {
        XmSparseMatrix dst = {};
        c.Status(XmSparse_MatrixAlloc(&dst, XM_SPARSE_CSR, 2, 3, reqNnz, XM_INDEX_I64), XM_OK,
                 "按需求数分配目标 CSR 成功");
        c.Status(XmSparse_MatrixAllocValues(&dst, reqNnz), XM_OK, "目标值数组分配成功");
        int64_t written = kSentinelI64;
        c.Status(XmSparse_Assemble(&coo, 2, 3, &dst, &written), XM_OK, "装配成功");
        c.Check(written == reqNnz, "装配写入数 = 询问段的需求数（两段式一致）");
        /* 重复项按插入序累加：1+2+3 = 6，4+5 = 9 */
        c.Check(dst.values[0] == 6.0, "重复项 (0,0) 的累加值 = 1+2+3 = 6（插入序）");
        c.Check(dst.values[1] == 9.0, "重复项 (1,2) 的累加值 = 4+5 = 9（插入序）");
        XmSparse_MatrixFree(&dst);
    }

    /* 容量不足 ⇒ XM_OVERFLOW 且写需求数（与询问段同值） */
    {
        XmSparseMatrix dst = {};
        c.Status(XmSparse_MatrixAlloc(&dst, XM_SPARSE_CSR, 2, 3, 1, XM_INDEX_I64), XM_OK,
                 "容量不足的目标分配成功");
        c.Status(XmSparse_MatrixAllocValues(&dst, 1), XM_OK, "容量不足的值数组分配成功");
        int64_t written = kSentinelI64;
        c.Status(XmSparse_Assemble(&coo, 2, 3, &dst, &written), XM_OVERFLOW, "容量不足判溢出");
        c.Check(written == reqNnz, "XM_OVERFLOW 写的需求数 = 询问段的需求数");
        XmSparse_MatrixFree(&dst);
    }

    /* 负路径：非法 COO ⇒ 坏参数且**不写需求数** */
    {
        int64_t bad = kSentinelI64;
        c.Status(XmSparse_AssembleAsk(nullptr, 2, 3, &bad, nullptr), XM_BAD_PARAM, "空 COO 判坏参数");
        c.Check(bad == kSentinelI64, "空 COO 时不写需求数出参");
        c.Status(XmSparse_AssembleAsk(&coo, 2, 3, nullptr, nullptr), XM_BAD_PARAM, "空需求数出参判坏参数");
        ri[4] = 9;   ///< 列索引越界
        int64_t bad2 = kSentinelI64;
        c.Status(XmSparse_AssembleAsk(&coo, 2, 3, &bad2, nullptr), XM_BAD_PARAM, "COO 越界判坏参数");
        c.Check(bad2 == kSentinelI64, "COO 越界时不写需求数出参");
        ri[4] = 2;
    }
    XmSparse_CooFree(&coo);
}

} /* namespace */

int XmTest_SparseStorage_Run(void)
{
    xmt::Case c;
    c.Check(xmref::RefSelfCheck(), "参照侧自校验通过（判据自身可靠）");
    RunIndexContract(c);
    RunConvertIndexNoAlloc(c);
    RunRoundTrip(c);
    RunAssemble(c);
    RunCooOutOfRange(c);
    RunTwoStage(c);
    RunNegPath(c);
    RunDeterminism(c);
    RunGoldenMatrix(c);
    RunAssembleAsk(c);
    return c.Report("SparseStorage");
}
