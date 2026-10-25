/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSparseBandBsrConvert.cpp
 *  模块:   tests/Unit/Sparse（L4 稀疏与图）/ bandbsrconv（带状 / 块稀疏 → CSR 套件）
 *  职责:   带状与块稀疏转 CSR 的结构不变量、异路参照对账与失败契约的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参照侧与被测侧异路（两条不同算法路径）**：
 *      - 带状：参照走**对角线主序**遍历（`d` = 对角线条号 ⇒ `i = j + d - upper`），
 *        被测走**行主序**扫描带行 ⇒ 两条寻址路径不同。
 *      - 块稀疏：参照走**逐元素暴力遍历**（每个逻辑元素**线性查找**所属块），
 *        被测走**块级流式**转换 ⇒ 两条路径不同。
 *      ⇒ 参照不是被测的影子（26 篇 A-041 / A-050 的教训：自研参照侧自己算错、
 *        却把正确的实现判成错）。参照侧另有**自校验**（`RefSelfCheck`）⇒ 参照坏了
 *        先红，而不是把被测判红。
 *
 *      **R2 判据是结构恒等式 + 逐元素位模式相等**：转换是**位精确搬运**（误差恒 0）
 *      ⇒ 03 篇 §8 范式 1 要求「逐元素位模式相等」的断言必须存在 ⇒ 每对元素
 *      **同时**断言 `Near(..., tol = 0, tolSrc)`（数值层，带容差出处）与
 *      `SameBits`（字节层，`memcmp` ⇒ 不触碰浮点 `==` 纪律）。
 *
 *      **R3 失败路径的字节级守值**：出参先填 `0xA5` 哨兵字节 ⇒ 能分辨"写了 0"
 *      与"根本没写"（22 篇 §3.1）；目标 CSR 的**三个缓冲**与源结构的缓冲在失败
 *      前后**逐字节**比对（`memcmp`）⇒ 失败不写出参是**可判定**的，不是"看起来没写"。
 *
 *      **R4 确定性**：同一源连续转换两次 ⇒ 目标的行指针 / 列索引 / 值**逐字节相同**
 *      ⇒ 位级可复现（03 篇 §6）。
 *
 *      **R5 极端维度的判据是「逻辑判据」而不是墙钟**：行数 = `INT64_MAX/8` 时，
 *      若实现仍按行累加需求数，它**根本不会返回** ⇒ 断言能完成即证明**判定点
 *      已被触达**（挂起 ⇒ 断言不完成 ⇒ 以超时保护判红）⇒ 墙钟只作辅助读数。
 *      ⇒ 另用「容量边界」把转换段**内部**的需求数逼出来（容量 = 需求数 − 1 ⇒
 *      必报 `XM_OVERFLOW` 且 `written` == 需求数）⇒ 闭式与行主序的**逐值相等**
 *      是**确定性**判据（不依赖任何计时）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Mem.h、XMath/Core/Precision.h、
 *           XMath/Core/Status.h、XMath/Sparse/Formats.h
 *  导出:   XmTest_SparseBandBsrConvert_Run
 *  不变量: ① 失败路径不写任何出参（`XM_OVERFLOW` 写需求数除外）；② 带状 → CSR 的
 *          `nnz` == 带内位置数（含值为 0 的位置）；③ 块稀疏 → CSR 的 `nnz` ==
 *          已存块覆盖的逻辑位置数；④ 目标每行的列索引严格升序；⑤ 极端行数下
 *          转换段**立即**给出判定（需求数与 `_Ask` 段逐值相等）
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev2  新增**极端维度判定点**用例组（26 篇 A-192）：行数 =
 *                        `INT64_MAX/8` 的带上，转换段必须立即给出
 *                        `XM_OVERFLOW` + 需求数（8，手算可核）、失败路径不写
 *                        出参、块稀疏侧的结构校验即拒（阴性结论）、以及
 *                        **闭式 vs 行主序**的逐值相等性（15 个形状族 × 三路
 *                        对账：测试侧双循环 / `_Ask` 段 / 转换段内部）。
 *      2026-10-24  rev1  初版（L4 第三波：带状 / 块稀疏 → CSR 格式转换套件）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

namespace {

/// 哨兵字节模式：`0xA5` ⇒ 与"全 0"可区分（能分辨"写了 0"与"根本没写"）
const unsigned char kSentinelByte = 0xA5u;

/// 结构体字段的哨兵值（失败时不得被改写）
constexpr uint32_t kStructSentinel = 0xDEADBEEFu;

/// 容差来源（数值断言**强制**注明出处；空串即判失败）
const char* const kTolExact = "位精确搬运 ⇒ 误差恒为 0（03 篇 §8 范式 1）⇒ 期望逐位相等，容差 0";

/* ── 字节级守值工具 ───────────────────────────────────────────────────────────*/

/// 把一个 int64 的字节填成哨兵模式
void FillSentinelI64(int64_t* v)
{
    std::memset(v, static_cast<int>(kSentinelByte), sizeof(int64_t));
}

/// 两个 double 是否**逐字节**相同（整数比较，不触碰浮点 `==` 纪律）
bool SameBits(double a, double b)
{
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

/// 读索引元素（按 `indexType` 分派；测试侧独立实现，不复用层内私有头）
int64_t IndexAt(const XmIndexArray& a, int64_t i)
{
    if (a.indexType == XM_INDEX_I32) {
        return static_cast<int64_t>(static_cast<const int32_t*>(a.data)[i]);
    }
    return static_cast<const int64_t*>(a.data)[i];
}

/// 写索引元素（按 `indexType` 分派）
void SetIndexAt(XmIndexArray& a, int64_t i, int64_t v)
{
    if (a.indexType == XM_INDEX_I32) {
        static_cast<int32_t*>(a.data)[i] = static_cast<int32_t>(v);
        return;
    }
    static_cast<int64_t*>(a.data)[i] = v;
}

/// 索引数组的**字节快照**（失败路径的逐字节守值判据）
std::vector<unsigned char> IndexBytes(const XmIndexArray& a)
{
    const int64_t width = (a.indexType == XM_INDEX_I32) ? 4 : 8;
    std::vector<unsigned char> out;
    if ((a.data == nullptr) || (a.count <= 0)) {
        return out;
    }
    out.resize(static_cast<size_t>(a.count * width));
    std::memcpy(out.data(), a.data, out.size());
    return out;
}

/// double 缓冲的**字节快照**
std::vector<unsigned char> DoubleBytes(const double* p, int64_t count)
{
    std::vector<unsigned char> out;
    if ((p == nullptr) || (count <= 0)) {
        return out;
    }
    out.resize(static_cast<size_t>(count * static_cast<int64_t>(sizeof(double))));
    std::memcpy(out.data(), p, out.size());
    return out;
}

/// 目标 CSR 的**完整快照**（三个缓冲 + 标量字段）
struct CsrSnapshot {
    std::vector<unsigned char> rowPtr;
    std::vector<unsigned char> colIdx;
    std::vector<unsigned char> values;
    int64_t nnz    = 0;
    uint8_t sorted = 0;

    /// 与另一份快照**逐字节**比较
    bool SameAs(const CsrSnapshot& o) const
    {
        return (rowPtr == o.rowPtr) && (colIdx == o.colIdx) && (values == o.values) &&
               (nnz == o.nnz) && (sorted == o.sorted);
    }
};

/// 取目标 CSR 的快照
CsrSnapshot SnapshotCsr(const XmSparseMatrix& m)
{
    CsrSnapshot s;
    s.rowPtr = IndexBytes(m.rowPtr);
    s.colIdx = IndexBytes(m.colIdx);
    s.values = DoubleBytes(m.values, m.colIdx.count);
    s.nnz    = m.nnz;
    s.sorted = m.sorted;
    return s;
}

/* ── 参照侧（**异路**：稠密小矩阵 + 暴力遍历） ───────────────────────────────*/

/// 参照：稠密小矩阵（行主序的稠密数组 —— 与被测的对角线 / 块级寻址异路）
struct RefDense {
    int64_t             rows = 0;
    int64_t             cols = 0;
    std::vector<double> cells;

    /// 取元素（越界返回 0）
    double At(int64_t i, int64_t j) const
    {
        if ((i < 0) || (i >= rows) || (j < 0) || (j >= cols)) {
            return 0.0;
        }
        return cells[static_cast<size_t>((i * cols) + j)];
    }

    /// 置元素
    void Put(int64_t i, int64_t j, double v)
    {
        cells[static_cast<size_t>((i * cols) + j)] = v;
    }
};

/// 参照：由**手写三元组**构造稠密矩阵（不经过任何带状 / 块级寻址公式）
RefDense RefDenseFromTriples(int64_t rows, int64_t cols, const int64_t* ri, const int64_t* ci,
                             const double* vv, size_t n)
{
    RefDense d;
    d.rows = rows;
    d.cols = cols;
    d.cells.assign(static_cast<size_t>(rows * cols), 0.0);
    for (size_t k = 0; k < n; ++k) {
        d.Put(ri[k], ci[k], vv[k]);
    }
    return d;
}

/// 参照：**带内判据**（独立公式 `-upper <= i - j <= lower` —— 不是被测的寻址公式）
bool RefInBand(int64_t i, int64_t j, int64_t lower, int64_t upper)
{
    const int64_t diag = i - j;
    return ((diag >= -upper) && (diag <= lower));
}

/// 参照：带状 → 稠密（**对角线主序**遍历 —— 与被测的行主序扫描异路）
RefDense RefBandToDense(const XmSparseBand& b)
{
    RefDense d;
    d.rows = b.rows;
    d.cols = b.cols;
    d.cells.assign(static_cast<size_t>(b.rows * b.cols), 0.0);
    if (b.data == nullptr) {
        return d;   // 空带 ⇒ 全零
    }
    const int64_t diags = b.lower + b.upper + 1;
    for (int64_t dg = 0; dg < diags; ++dg) {
        for (int64_t j = 0; j < b.cols; ++j) {
            const int64_t i = j + dg - b.upper;   // 该对角线上的行号
            if ((i < 0) || (i >= b.rows)) {
                continue;
            }
            d.Put(i, j, b.data[(dg * b.ld) + j]);
        }
    }
    return d;
}

/// 参照：块稀疏 → 稠密（**逐元素暴力遍历** —— 每个逻辑元素线性查找所属块）
RefDense RefBsrToDense(const XmSparseBsr& b)
{
    RefDense d;
    d.rows = b.logicalRows;
    d.cols = b.logicalCols;
    d.cells.assign(static_cast<size_t>(b.logicalRows * b.logicalCols), 0.0);
    if (b.blockValues == nullptr) {
        return d;   // 无块 ⇒ 全零
    }
    const int64_t perBlock = b.blockRows * b.blockCols;
    for (int64_t i = 0; i < b.logicalRows; ++i) {
        const int64_t bi   = i / b.blockRows;
        const int64_t li   = i % b.blockRows;
        const int64_t beg  = IndexAt(b.rowPtr, bi);
        const int64_t end  = IndexAt(b.rowPtr, bi + 1);
        for (int64_t j = 0; j < b.logicalCols; ++j) {
            const int64_t bj = j / b.blockCols;
            int64_t k = -1;
            for (int64_t kk = beg; kk < end; ++kk) {   // **线性查找**（暴力路径）
                if (IndexAt(b.colIdx, kk) == bj) {
                    k = kk;
                    break;
                }
            }
            if (k < 0) {
                continue;   // 未存块 = 结构性零
            }
            const int64_t lj = j % b.blockCols;
            d.Put(i, j, b.blockValues[(k * perBlock) + (li * b.blockCols) + lj]);
        }
    }
    return d;
}

/// 参照：在 CSR 里查 (i,j) 的值（**线性扫描该行** —— 与转换的流式写入异路）
/// @param[out] out  查到的值（不在结构里 ⇒ 0.0）
/// @return 该位置是否**存在于结构中**（区分"结构性零"与"值为 0 的元"）
bool CsrLookup(const XmSparseMatrix& m, int64_t i, int64_t j, double* out)
{
    *out = 0.0;
    if ((i < 0) || (i >= m.rows) || (j < 0) || (j >= m.cols)) {
        return false;
    }
    const int64_t beg = IndexAt(m.rowPtr, i);
    const int64_t end = IndexAt(m.rowPtr, i + 1);
    for (int64_t k = beg; k < end; ++k) {
        if (IndexAt(m.colIdx, k) == j) {
            *out = (m.values != nullptr) ? m.values[k] : 0.0;
            return true;
        }
    }
    return false;
}

/// 参照侧**自校验**：用已知闭式答案验证参照自身（失败即判据失效）
bool RefSelfCheck()
{
    // ① 稠密参照：手写三元组落在正确单元
    {
        const int64_t ri[3] = {0, 1, 2};
        const int64_t ci[3] = {1, 0, 2};
        const double  vv[3] = {1.5, -2.5, 3.5};
        const RefDense d = RefDenseFromTriples(3, 3, ri, ci, vv, 3);
        if (!SameBits(d.At(0, 1), 1.5)) {
            return false;
        }
        if (!SameBits(d.At(1, 0), -2.5)) {
            return false;
        }
        if (!SameBits(d.At(2, 2), 3.5)) {
            return false;
        }
        if (!SameBits(d.At(0, 0), 0.0)) {
            return false;
        }
    }
    // ② 带内判据：带外 ⇒ 假
    {
        if (!RefInBand(0, 0, 1, 1)) {
            return false;
        }
        if (!RefInBand(1, 0, 1, 1)) {
            return false;
        }
        if (!RefInBand(0, 1, 1, 1)) {
            return false;
        }
        if (RefInBand(2, 0, 1, 1)) {
            return false;
        }
        if (RefInBand(0, 2, 1, 1)) {
            return false;
        }
    }
    // ③ 带状 → 稠密（对角线主序）：3×3、下带 1、上带 1 的已知带
    {
        XmSparseBand b = {};
        if (!XM_SUCCEEDED(XmSparse_BandAlloc(&b, 3, 3, 1, 1))) {
            return false;
        }
        if (!XM_SUCCEEDED(XmSparse_BandSet(&b, 0, 0, 1.0))) {
            return false;
        }
        if (!XM_SUCCEEDED(XmSparse_BandSet(&b, 1, 0, 2.0))) {
            return false;
        }
        if (!XM_SUCCEEDED(XmSparse_BandSet(&b, 2, 1, 3.0))) {
            return false;
        }
        if (!XM_SUCCEEDED(XmSparse_BandSet(&b, 1, 2, 4.0))) {
            return false;
        }
        const RefDense d = RefBandToDense(b);
        XmSparse_BandFree(&b);
        if (!SameBits(d.At(0, 0), 1.0) || !SameBits(d.At(1, 0), 2.0)) {
            return false;
        }
        if (!SameBits(d.At(2, 1), 3.0) || !SameBits(d.At(1, 2), 4.0)) {
            return false;
        }
        if (!SameBits(d.At(0, 1), 0.0) || !SameBits(d.At(2, 2), 0.0)) {
            return false;
        }
    }
    // ④ 块稀疏 → 稠密（逐元素暴力）：2×2 逻辑矩阵、1×1 块、只存 (0,0) 与 (1,1)
    {
        XmSparseBsr s = {};
        if (!XM_SUCCEEDED(XmSparse_BsrAlloc(&s, 1, 1, 2, 2, 2, XM_INDEX_I64))) {
            return false;
        }
        SetIndexAt(s.rowPtr, 0, 0);
        SetIndexAt(s.rowPtr, 1, 1);
        SetIndexAt(s.rowPtr, 2, 2);
        SetIndexAt(s.colIdx, 0, 0);
        SetIndexAt(s.colIdx, 1, 1);
        s.nnzBlocks   = 2;
        s.blockValues[0] = 7.0;
        s.blockValues[1] = 8.0;
        const RefDense d = RefBsrToDense(s);
        XmSparse_BsrFree(&s);
        if (!SameBits(d.At(0, 0), 7.0) || !SameBits(d.At(1, 1), 8.0)) {
            return false;
        }
        if (!SameBits(d.At(0, 1), 0.0) || !SameBits(d.At(1, 0), 0.0)) {
            return false;
        }
    }
    return true;
}

/* ── 被测侧的数据构造 ─────────────────────────────────────────────────────────*/

/// 带状：按稠密参照填带（带外位置跳过 —— 带外无处可写）
bool BuildBand(XmSparseBand* b, int64_t rows, int64_t cols, int64_t lower, int64_t upper,
               const RefDense& d)
{
    if (!XM_SUCCEEDED(XmSparse_BandAlloc(b, rows, cols, lower, upper))) {
        return false;
    }
    for (int64_t i = 0; i < rows; ++i) {
        for (int64_t j = 0; j < cols; ++j) {
            if (!RefInBand(i, j, lower, upper)) {
                continue;
            }
            if (!XM_SUCCEEDED(XmSparse_BandSet(b, i, j, d.At(i, j)))) {
                return false;
            }
        }
    }
    return true;
}

/// 块的位置（`(br, bc)`）
struct BlockSpec {
    int64_t br;
    int64_t bc;
};

/// 块稀疏：按稠密参照填块（块规格须已按 `(br, bc)` 升序 —— 块行内块列升序是硬契约）
bool BuildBsr(XmSparseBsr* b, int64_t blockRows, int64_t blockCols, int64_t logicalRows,
              int64_t logicalCols, const BlockSpec* specs, size_t nspec, const RefDense& d)
{
    for (size_t s = 1; s < nspec; ++s) {
        if ((specs[s - 1].br > specs[s].br) ||
            ((specs[s - 1].br == specs[s].br) && (specs[s - 1].bc >= specs[s].bc))) {
            return false;   // 规格未按 (br, bc) 严格升序 ⇒ 测试数据自身非法
        }
    }
    if (!XM_SUCCEEDED(XmSparse_BsrAlloc(b, blockRows, blockCols, logicalRows, logicalCols,
                                        static_cast<int64_t>(nspec), XM_INDEX_I64))) {
        return false;
    }
    const int64_t blockRowCount = (logicalRows / blockRows) + ((logicalRows % blockRows) ? 1 : 0);
    // 块行指针
    int64_t k = 0;
    SetIndexAt(b->rowPtr, 0, 0);
    for (int64_t br = 0; br < blockRowCount; ++br) {
        int64_t cnt = 0;
        for (size_t s = 0; s < nspec; ++s) {
            if (specs[s].br == br) {
                ++cnt;
            }
        }
        k += cnt;
        SetIndexAt(b->rowPtr, br + 1, k);
    }
    // 块列索引（规格已升序 ⇒ 直接顺序写入）
    k = 0;
    for (size_t s = 0; s < nspec; ++s) {
        SetIndexAt(b->colIdx, static_cast<int64_t>(s), specs[s].bc);
    }
    b->nnzBlocks = static_cast<int64_t>(nspec);
    // 块数据（**按同一顺序**填 ⇒ 块 k 的数据在 `k * perBlock`）
    const int64_t perBlock = blockRows * blockCols;
    for (size_t s = 0; s < nspec; ++s) {
        const int64_t base = static_cast<int64_t>(s) * perBlock;
        for (int64_t li = 0; li < blockRows; ++li) {
            for (int64_t lj = 0; lj < blockCols; ++lj) {
                const int64_t i = (specs[s].br * blockRows) + li;
                const int64_t j = (specs[s].bc * blockCols) + lj;
                const double v   = (i < logicalRows) && (j < logicalCols) ? d.At(i, j) : 0.0;
                b->blockValues[base + (li * blockCols) + lj] = v;
            }
        }
    }
    return true;
}

/// 手工搭一个 CSR 目标（负路径用：行指针 / 列索引缓冲长度不足、仅结构等）
/// @note `capNnz` 与 `colLen` **分开给**：容量（`nnz`）与列索引缓冲长度在手工结构里
///       可以不一致 ⇒ 转换入口必须**分别**判这两条（容量不足 ⇒ OVERFLOW；容量够但
///       缓冲不足 ⇒ BAD_PARAM）。
/// @note **值数组按容量 `capNnz` 给，不按 `colLen` 给**：`XmSparse_MatrixAllocValues`
///       要求 `capacityNnz >= m->nnz`，而 `m->nnz` 的语义是**容量** `capNnz`
///       （见下）。若把值数组也按 `colLen` 给，则 `colLen < capNnz` 的那条负路径
///       （"容量够但列索引缓冲不足"）在**搭结构时**就被判掉 ⇒ 该负路径**根本走不到**
///       转换入口（断言形同虚设），且已分配的行指针 / 列索引缓冲**无人释放**。
/// @note **所有权契约**：成功 ⇒ `*m` 持有三个缓冲（`rowPtr` / `colIdx` / `values`），
///       各自 `owned = 1` ⇒ **调用方必须**用 `XmSparse_MatrixFree(&m)` 释放（它按
///       `owned` / `valuesOwned` 逐个回收，见 `src/Sparse/Storage/Matrix.cpp`）。
///       失败 ⇒ `*m` **完全不被改写**（本函数内部自建局部量并自释放）⇒ 调用方
///       **不得**再对 `*m` 调 `XmSparse_MatrixFree`（否则重复释放）。
bool MakeRawCsr(XmSparseMatrix* m, int64_t rows, int64_t cols, int64_t ptrLen, int64_t colLen,
                int64_t capNnz, bool withValues, XmIndexType type)
{
    XmSparseMatrix tmp = {};
    tmp.structSize = sizeof(XmSparseMatrix);
    tmp.kind       = XM_SPARSE_CSR;
    tmp.rows       = rows;
    tmp.cols       = cols;
    tmp.nnz        = capNnz;   // **容量语义**
    tmp.sorted     = 0;
    tmp.values     = nullptr;
    tmp.valuesOwned = 0;
    XmStatus st = XmSparse_IndexArrayAlloc(&tmp.rowPtr, ptrLen, type);
    if (!XM_SUCCEEDED(st)) {
        return false;
    }
    st = XmSparse_IndexArrayAlloc(&tmp.colIdx, colLen, type);
    if (!XM_SUCCEEDED(st)) {
        XmSparse_IndexArrayFree(&tmp.rowPtr);
        return false;
    }
    if (withValues) {
        // 值数组容量按**容量语义**给（`capNnz`），不是按列索引缓冲长度（`colLen`）
        st = XmSparse_MatrixAllocValues(&tmp, capNnz);
        if (!XM_SUCCEEDED(st)) {
            // 失败路径自回收（局部量尚未发布给调用方 ⇒ 调用方无从释放 ⇒ 必须在此释放）
            XmSparse_IndexArrayFree(&tmp.rowPtr);
            XmSparse_IndexArrayFree(&tmp.colIdx);
            return false;
        }
    }
    // **全部成功才发布**给调用方（失败时 `*m` 一字未动 ⇒ 调用方不必也不能释放）
    *m = tmp;
    return true;
}

/// 目标 CSR 的**标准搭法**（按需求量预分配）
bool MakeCsr(XmSparseMatrix* m, int64_t rows, int64_t cols, int64_t capacity, XmIndexType type)
{
    XmStatus st = XmSparse_MatrixAlloc(m, XM_SPARSE_CSR, rows, cols, capacity, type);
    if (!XM_SUCCEEDED(st)) {
        return false;
    }
    st = XmSparse_MatrixAllocValues(m, capacity);
    if (!XM_SUCCEEDED(st)) {
        XmSparse_MatrixFree(m);
        return false;
    }
    return true;
}

/// Ask 段的负路径：**故意**用越界的索引宽度调 Ask 入口（验证「索引宽度非法 ⇒ 判坏参数」）
/// @note **为什么这里要关掉 UBSan 的枚举校验（且只关这一项）**：
///       本函数的**测试意图**就是构造一个**越界**的 `XmIndexType`（枚举域只有
///       `XM_INDEX_I32 = 0` / `XM_INDEX_I64 = 1`，这里给 **7**）⇒ 再把它传给
///       `XmSparse_BandToCsrAsk`，以验证库入口的「索引宽度非法 ⇒ 判坏参数」守卫
///       **可达**（不构造越界值 ⇒ 该守卫永远走不到 ⇒ 等于没测）。
///       而 UBSan 的 `-fsanitize=enum` 校验的正是「读取一个不合法枚举值」⇒ 它会把
///       这条**故意为之**的越界读报成运行时错误（实测：`load of value 7, which is
///       not a valid value for type 'XmIndexType'`）⇒ 门禁必红。
///       ⇒ 故本函数**只**关 **enum 这一项**消毒器（`no_sanitize("enum")`）：
///       **地址消毒器（ASan）与其余 UBSan 子项（越界 / 溢出 / 对齐 / 有符号溢出…）
///       全部照常生效** ⇒ 本 TU 的其余部分与本函数内的其余代码仍受完整监督。
///       之所以把越界构造**收进本辅助函数**（而不是给整个用例函数加属性）：属性的
///       作用域越小，被削弱的消毒覆盖面越小（实测：GCC 15.2 下本函数在 -O0 / -O2
///       均生效，且被内联进调用方后抑制依然保留）。
/// @note **断言未被削弱**：本函数只负责「制造越界值 + 调用入口 + 返回状态码」；
///       判坏参数与「需求数出参逐字节未动」两条**断言仍留在用例函数里**执行。
#if defined(__GNUC__) || defined(__clang__)
__attribute__((no_sanitize("enum")))
#endif
XmStatus AskWithInvalidIndexType(const XmSparseBand* b, int64_t* requiredNnz)
{
    // ⚠ 非法枚举值**运行期**构造（编译期强转会被 -Wconversion 当越界拒掉）
    int rawType = 7;
    XmIndexType badType = XM_INDEX_I64;
    std::memcpy(&badType, &rawType, sizeof(badType));
    return XmSparse_BandToCsrAsk(b, badType, requiredNnz, nullptr);
}

/* ── 用例 ─────────────────────────────────────────────────────────────────────*/

/// 带状 → CSR：需求量、逐元素对账、结构不变量
void RunBandToCsr(xmt::Case& c)
{
    const int64_t rows   = 6;
    const int64_t cols   = 8;
    const int64_t lower  = 2;
    const int64_t upper  = 3;

    // 稠密参照（手写三元组；含一个**显式 0** 与半整数 ⇒ 可逐位比对）
    // ⚠ 三元组必须**全部落在带内**（带外位置无处可写 ⇒ 参照与带本就不同）
    const int64_t ri[9] = {0, 0, 1, 2, 3, 3, 4, 4, 5};
    const int64_t ci[9] = {0, 3, 0, 2, 1, 4, 3, 2, 5};
    const double  vv[9] = {1.0, 0.5, 2.0, -3.0, 4.0, 0.0, 5.5, -6.0, 7.0};
    const RefDense d = RefDenseFromTriples(rows, cols, ri, ci, vv, 9);

    XmSparseBand b = {};
    if (!BuildBand(&b, rows, cols, lower, upper, d)) {
        c.Check(false, "带状构造成功");
        return;
    }
    c.Check(XM_SUCCEEDED(XmSparse_ValidateBand(&b)), "带状结构合法");

    // 参照侧（对角线主序）与手写三元组逐位一致 ⇒ 参照自身可靠
    {
        const RefDense back = RefBandToDense(b);
        bool same = true;
        for (int64_t i = 0; i < rows; ++i) {
            for (int64_t j = 0; j < cols; ++j) {
                if (!SameBits(back.At(i, j), d.At(i, j))) {
                    same = false;
                }
            }
        }
        c.Check(same, "参照侧（对角线主序回读）与手写三元组逐位一致");
    }

    // 需求量（两段式第一段）
    int64_t required = 0;
    int64_t requiredBytes = 0;
    c.Status(XmSparse_BandToCsrAsk(&b, XM_INDEX_I64, &required, &requiredBytes), XM_OK,
             "带状转 CSR 的 Ask 段成功");
    c.Check(required > 0, "带状转 CSR 的需求数大于 0");
    c.Check(requiredBytes > 0, "带状转 CSR 的需求字节数大于 0");
    {
        // 需求数 == 带内位置数（**含值为 0 的位置**）
        int64_t area = 0;
        for (int64_t i = 0; i < rows; ++i) {
            for (int64_t j = 0; j < cols; ++j) {
                if (RefInBand(i, j, lower, upper)) {
                    ++area;
                }
            }
        }
        c.Check(required == area, "带状转 CSR 的需求数 == 带内位置数");
        c.Check(area < (rows * cols), "带内位置数严格小于全矩阵位置数（本例带是真窄带）");
        // ★ **实测读数**（钉成断言 ⇒ 判据不是"一致"两个字）
        c.Check(required == 32, "带状转 CSR 的需求数实测 == 32（本例带内位置数）");
        c.Check(area == 32, "带内位置数实测 == 32");
        c.Check((rows * cols) - area == 16, "带外位置数实测 == 16（48 − 32）");
    }
    {
        int64_t onlyNnz = 0;
        c.Status(XmSparse_BandToCsrAsk(&b, XM_INDEX_I64, &onlyNnz, nullptr), XM_OK,
                 "Ask 段的 requiredBytes 可为 NULL");
        c.Check(onlyNnz == required, "Ask 段在 requiredBytes 为 NULL 时需求数不变");
    }
    {
        int64_t i32Bytes = 0;
        c.Status(XmSparse_BandToCsrAsk(&b, XM_INDEX_I32, &required, &i32Bytes), XM_OK,
                 "Ask 段接受 I32 索引宽度");
        c.Check(i32Bytes < requiredBytes, "I32 目标的需求字节数严格小于 I64");
    }

    // 转换本体
    XmSparseMatrix m = {};
    if (!MakeCsr(&m, rows, cols, required, XM_INDEX_I64)) {
        c.Check(false, "目标 CSR 预分配成功");
        XmSparse_BandFree(&b);
        return;
    }
    int64_t written = 0;
    c.Status(XmSparse_BandToCsr(&b, &m, &written), XM_OK, "带状转 CSR 成功");
    c.Check(written == required, "写入的非零元个数 == 需求数");
    c.Check(m.nnz == required, "目标 CSR 的 nnz == 需求数");
    c.Check(m.sorted == 1, "目标 CSR 标记为已排序");

    // 行指针结构
    c.Check(IndexAt(m.rowPtr, 0) == 0, "行指针首项为 0");
    c.Check(IndexAt(m.rowPtr, rows) == required, "行指针末项 == 非零元个数");
    {
        // ★ **实测读数**：本例 6×8 带（lower=2 / upper=3）的行指针逐项钉死
        //   逐行元素数 = 4 / 5 / 6 / 6 / 6 / 5 ⇒ 前缀和 = 0 / 4 / 9 / 15 / 21 / 27 / 32
        const int64_t expect[7] = {0, 4, 9, 15, 21, 27, 32};
        bool same = true;
        for (int64_t i = 0; i < 7; ++i) {
            if (IndexAt(m.rowPtr, i) != expect[i]) {
                same = false;
            }
        }
        c.Check(same, "带状转 CSR 的行指针实测 == {0,4,9,15,21,27,32}");
        const int64_t perRow[6] = {4, 5, 6, 6, 6, 5};
        bool sameRows = true;
        for (int64_t i = 0; i < 6; ++i) {
            if ((IndexAt(m.rowPtr, i + 1) - IndexAt(m.rowPtr, i)) != perRow[i]) {
                sameRows = false;
            }
        }
        c.Check(sameRows, "带状转 CSR 的逐行元素数实测 == {4,5,6,6,6,5}");
    }
    {
        bool mono = true;
        for (int64_t i = 0; i < rows; ++i) {
            if (IndexAt(m.rowPtr, i) > IndexAt(m.rowPtr, i + 1)) {
                mono = false;
            }
        }
        c.Check(mono, "行指针单调不减");
    }
    {
        bool asc = true;
        bool inRange = true;
        for (int64_t i = 0; i < rows; ++i) {
            const int64_t beg = IndexAt(m.rowPtr, i);
            const int64_t end = IndexAt(m.rowPtr, i + 1);
            for (int64_t k = beg + 1; k < end; ++k) {
                if (IndexAt(m.colIdx, k - 1) >= IndexAt(m.colIdx, k)) {
                    asc = false;
                }
            }
            for (int64_t k = beg; k < end; ++k) {
                if ((IndexAt(m.colIdx, k) < 0) || (IndexAt(m.colIdx, k) >= cols)) {
                    inRange = false;
                }
            }
        }
        c.Check(asc, "目标每行的列索引严格升序");
        c.Check(inRange, "目标列索引全部落在 [0, cols)");
    }

    // 逐元素对账（参照 = 对角线主序回读的稠密矩阵；被测 = 转换出的 CSR）
    {
        const RefDense back = RefBandToDense(b);
        bool bitAll   = true;
        bool shapeAll = true;
        for (int64_t i = 0; i < rows; ++i) {
            for (int64_t j = 0; j < cols; ++j) {
                double got = 0.0;
                const bool present = CsrLookup(m, i, j, &got);
                const bool expectPresent = RefInBand(i, j, lower, upper);
                if (present != expectPresent) {
                    shapeAll = false;
                }
                const double want = back.At(i, j);
                if (!SameBits(got, want)) {
                    bitAll = false;
                }
                c.Near("带状转 CSR 的元素与参照逐位相等", got, want, 0.0, kTolExact);
            }
        }
        c.Check(bitAll, "带状转 CSR 的全部元素逐字节相等（位精确搬运）");
        c.Check(shapeAll, "带状转 CSR 的结构位置集合 == 带内位置集合（含值为 0 的位置）");
    }

    // 块对齐：带内位置在 CSR 里**连续成段**（每行的列区间与带判据一致）
    {
        bool seg = true;
        for (int64_t i = 0; i < rows; ++i) {
            const int64_t beg = IndexAt(m.rowPtr, i);
            const int64_t end = IndexAt(m.rowPtr, i + 1);
            int64_t expect = beg;
            for (int64_t j = 0; j < cols; ++j) {
                if (!RefInBand(i, j, lower, upper)) {
                    continue;
                }
                if ((expect >= end) || (IndexAt(m.colIdx, expect) != j)) {
                    seg = false;
                    break;
                }
                ++expect;
            }
            if (expect != end) {
                seg = false;
            }
        }
        c.Check(seg, "带状转 CSR 的每行含带内列**连续成段**（块对齐自洽）");
    }

    XmSparse_MatrixFree(&m);
    XmSparse_BandFree(&b);
}

/// 块稀疏 → CSR：需求量、逐元素对账、块对齐自洽
void RunBsrToCsr(xmt::Case& c)
{
    const int64_t blockRows   = 2;
    const int64_t blockCols   = 3;
    const int64_t logicalRows = 5;
    const int64_t logicalCols = 7;

    // 稠密参照（手写三元组）
    // ⚠ 三元组必须**全部落在已存块内**（未存块 = 结构性零 ⇒ 参照与块本就不同）
    const int64_t ri[8] = {0, 1, 2, 3, 4, 0, 2, 4};
    const int64_t ci[8] = {0, 1, 3, 4, 0, 6, 4, 6};
    const double  vv[8] = {1.0, 2.0, 3.0, -4.0, 5.0, 6.5, -7.0, 8.0};
    const RefDense d = RefDenseFromTriples(logicalRows, logicalCols, ri, ci, vv, 8);

    // 块规格（按 (br, bc) 升序）：含**尾部残块行**（br=2 只剩 1 行）与
    // **尾部残块列**（bc=2 只剩 1 列），以及一个**列间隙**（br=0 缺 bc=1）
    const BlockSpec specs[5] = {{0, 0}, {0, 2}, {1, 1}, {2, 0}, {2, 2}};

    XmSparseBsr s = {};
    if (!BuildBsr(&s, blockRows, blockCols, logicalRows, logicalCols, specs, 5, d)) {
        c.Check(false, "块稀疏构造成功");
        return;
    }
    c.Check(XM_SUCCEEDED(XmSparse_ValidateBsr(&s)), "块稀疏结构合法");

    // 参照侧（逐元素暴力遍历）与手写三元组逐位一致 ⇒ 参照自身可靠
    {
        const RefDense back = RefBsrToDense(s);
        bool same = true;
        for (int64_t i = 0; i < logicalRows; ++i) {
            for (int64_t j = 0; j < logicalCols; ++j) {
                if (!SameBits(back.At(i, j), d.At(i, j))) {
                    same = false;
                }
            }
        }
        c.Check(same, "参照侧（逐元素暴力遍历）与手写三元组逐位一致");
    }

    // 需求量
    int64_t required = 0;
    int64_t requiredBytes = 0;
    c.Status(XmSparse_BsrToCsrAsk(&s, XM_INDEX_I64, &required, &requiredBytes), XM_OK,
             "块稀疏转 CSR 的 Ask 段成功");
    c.Check(required > 0, "块稀疏转 CSR 的需求数大于 0");
    c.Check(requiredBytes > 0, "块稀疏转 CSR 的需求字节数大于 0");
    {
        // 需求数 == 已存块覆盖的逻辑位置数（**不含未存块**）
        int64_t covered = 0;
        for (size_t t = 0; t < 5; ++t) {
            const int64_t rcount = ((specs[t].br * blockRows) + blockRows <= logicalRows)
                                       ? blockRows
                                       : logicalRows - (specs[t].br * blockRows);
            const int64_t ccount = ((specs[t].bc * blockCols) + blockCols <= logicalCols)
                                       ? blockCols
                                       : logicalCols - (specs[t].bc * blockCols);
            covered += rcount * ccount;
        }
        c.Check(required == covered, "块稀疏转 CSR 的需求数 == 已存块覆盖的逻辑位置数");
        c.Check(required < (logicalRows * logicalCols),
                "覆盖位置数严格小于全矩阵位置数（未存块不计入）");
        // ★ **实测读数**：5 个已存块（br=0: bc=0,2 / br=1: bc=1 / br=2: bc=0,2）
        //   覆盖 18 个逻辑位置；未存块覆盖 35 − 18 = 17 个位置（结构性零）
        c.Check(required == 18, "块稀疏转 CSR 的需求数实测 == 18（已存块覆盖的逻辑位置数）");
        c.Check(covered == 18, "已存块覆盖位置数实测 == 18");
        c.Check((logicalRows * logicalCols) - covered == 17, "未存块覆盖的位置数实测 == 17（35 − 18）");
        // 尾部残块：br=2 只剩 1 个逻辑行；bc=2 只剩 1 个逻辑列
        c.Check(logicalRows - (2 * blockRows) == 1, "尾部残块行实测只剩 1 个逻辑行");
        c.Check(logicalCols - (2 * blockCols) == 1, "尾部残块列实测只剩 1 个逻辑列");
    }

    // 转换本体
    XmSparseMatrix m = {};
    if (!MakeCsr(&m, logicalRows, logicalCols, required, XM_INDEX_I64)) {
        c.Check(false, "目标 CSR 预分配成功");
        XmSparse_BsrFree(&s);
        return;
    }
    int64_t written = 0;
    c.Status(XmSparse_BsrToCsr(&s, &m, &written), XM_OK, "块稀疏转 CSR 成功");
    c.Check(written == required, "写入的非零元个数 == 需求数");
    c.Check(m.nnz == required, "目标 CSR 的 nnz == 需求数");
    c.Check(m.sorted == 1, "目标 CSR 标记为已排序");
    c.Check(IndexAt(m.rowPtr, 0) == 0, "行指针首项为 0");
    c.Check(IndexAt(m.rowPtr, logicalRows) == required, "行指针末项 == 非零元个数");
    {
        // ★ **实测读数**：本例 5×7 逻辑矩阵（块 2×3）的行指针逐项钉死
        //   逐行元素数 = 4 / 4 / 3 / 3 / 4 ⇒ 前缀和 = 0 / 4 / 8 / 11 / 14 / 18
        const int64_t expect[6] = {0, 4, 8, 11, 14, 18};
        bool same = true;
        for (int64_t i = 0; i < 6; ++i) {
            if (IndexAt(m.rowPtr, i) != expect[i]) {
                same = false;
            }
        }
        c.Check(same, "块稀疏转 CSR 的行指针实测 == {0,4,8,11,14,18}");
        const int64_t perRow[5] = {4, 4, 3, 3, 4};
        bool sameRows = true;
        for (int64_t i = 0; i < 5; ++i) {
            if ((IndexAt(m.rowPtr, i + 1) - IndexAt(m.rowPtr, i)) != perRow[i]) {
                sameRows = false;
            }
        }
        c.Check(sameRows, "块稀疏转 CSR 的逐行元素数实测 == {4,4,3,3,4}");
        // 行 0 的列集合实测 == {0,1,2,6}（块 (0,0) 宽 3 + 块 (0,2) 尾列 1，中间缺 bc=1）
        const int64_t cols0[4] = {0, 1, 2, 6};
        bool sameCols = true;
        for (int64_t k = 0; k < 4; ++k) {
            if (IndexAt(m.colIdx, k) != cols0[k]) {
                sameCols = false;
            }
        }
        c.Check(sameCols, "块稀疏转 CSR 的第 0 行列索引实测 == {0,1,2,6}（块列间隙可见）");
    }
    {
        bool asc = true;
        for (int64_t i = 0; i < logicalRows; ++i) {
            const int64_t beg = IndexAt(m.rowPtr, i);
            const int64_t end = IndexAt(m.rowPtr, i + 1);
            for (int64_t k = beg + 1; k < end; ++k) {
                if (IndexAt(m.colIdx, k - 1) >= IndexAt(m.colIdx, k)) {
                    asc = false;
                }
            }
        }
        c.Check(asc, "目标每行的列索引严格升序");
    }

    // 逐元素对账（参照 = 逐元素暴力遍历 BSR；被测 = 转换出的 CSR）
    {
        const RefDense back = RefBsrToDense(s);
        bool bitAll = true;
        for (int64_t i = 0; i < logicalRows; ++i) {
            for (int64_t j = 0; j < logicalCols; ++j) {
                double got = 0.0;
                (void)CsrLookup(m, i, j, &got);
                const double want = back.At(i, j);
                if (!SameBits(got, want)) {
                    bitAll = false;
                }
                c.Near("块稀疏转 CSR 的元素与参照逐位相等", got, want, 0.0, kTolExact);
            }
        }
        c.Check(bitAll, "块稀疏转 CSR 的全部元素逐字节相等（位精确搬运）");
    }

    // 结构存在性：**已存块覆盖的位置存在；未存块覆盖的位置不存在**（结构性零）
    {
        bool cover[8][8];
        for (int64_t i = 0; i < logicalRows; ++i) {
            for (int64_t j = 0; j < logicalCols; ++j) {
                const int64_t br = i / blockRows;
                const int64_t bc = j / blockCols;
                bool covered = false;
                for (size_t t = 0; t < 5; ++t) {
                    if ((specs[t].br == br) && (specs[t].bc == bc)) {
                        covered = true;
                    }
                }
                cover[i][j] = covered;
            }
        }
        bool shapeAll = true;
        for (int64_t i = 0; i < logicalRows; ++i) {
            for (int64_t j = 0; j < logicalCols; ++j) {
                double got = 0.0;
                if (CsrLookup(m, i, j, &got) != cover[i][j]) {
                    shapeAll = false;
                }
            }
        }
        c.Check(shapeAll, "块稀疏转 CSR 的结构位置集合 == 已存块覆盖的位置集合");
    }

    // 块对齐与块宽自洽：每个已存块在 CSR 里对应**连续升序的列段**，长度 == 有效块宽
    {
        bool align = true;
        for (size_t t = 0; t < 5; ++t) {
            const int64_t br     = specs[t].br;
            const int64_t bc     = specs[t].bc;
            const int64_t rowIdx = br * blockRows;   // 块行的首行
            if (rowIdx >= logicalRows) {
                continue;
            }
            const int64_t rcount = ((br * blockRows) + blockRows <= logicalRows)
                                       ? blockRows
                                       : logicalRows - (br * blockRows);
            const int64_t ccount = ((bc * blockCols) + blockCols <= logicalCols)
                                       ? blockCols
                                       : logicalCols - (bc * blockCols);
            for (int64_t li = 0; li < rcount; ++li) {
                const int64_t i     = rowIdx + li;
                const int64_t beg   = IndexAt(m.rowPtr, i);
                const int64_t end   = IndexAt(m.rowPtr, i + 1);
                int64_t expect      = beg;
                bool foundRun       = false;
                for (int64_t k = beg; k < end; ++k) {
                    if (IndexAt(m.colIdx, k) == (bc * blockCols)) {
                        foundRun = true;
                        expect   = k;
                        break;
                    }
                }
                if (!foundRun) {
                    align = false;
                    continue;
                }
                for (int64_t lj = 0; lj < ccount; ++lj) {
                    if ((expect >= end) || (IndexAt(m.colIdx, expect) != (bc * blockCols) + lj)) {
                        align = false;
                        break;
                    }
                    ++expect;
                }
            }
        }
        c.Check(align, "每个已存块在 CSR 里对应连续升序的列段（块宽自洽）");
    }

    XmSparse_MatrixFree(&m);
    XmSparse_BsrFree(&s);
}

/// 带内零值不丢弃、±Inf 允许、NaN 判坏参数
void RunZeroInfNaN(xmt::Case& c)
{
    const int64_t rows  = 4;
    const int64_t cols  = 4;
    const int64_t lower = 1;
    const int64_t upper = 1;

    // ① 带内显式 0 ⇒ **必须**进入 CSR 的结构（带内零值不丢弃）
    {
        XmSparseBand b = {};
        if (!XM_SUCCEEDED(XmSparse_BandAlloc(&b, rows, cols, lower, upper))) {
            c.Check(false, "零值用例的带状分配成功");
            return;
        }
        c.Status(XmSparse_BandSet(&b, 1, 1, 0.0), XM_OK, "写入带内的 0 合法");
        int64_t required = 0;
        c.Status(XmSparse_BandToCsrAsk(&b, XM_INDEX_I64, &required, nullptr), XM_OK,
                 "零值用例的 Ask 段成功");
        XmSparseMatrix m = {};
        if (!MakeCsr(&m, rows, cols, required, XM_INDEX_I64)) {
            c.Check(false, "零值用例的目标 CSR 预分配成功");
            XmSparse_BandFree(&b);
            return;
        }
        int64_t written = 0;
        c.Status(XmSparse_BandToCsr(&b, &m, &written), XM_OK, "零值用例的转换成功");
        double got = 1.0;
        const bool present = CsrLookup(m, 1, 1, &got);
        c.Check(present, "带内的 0 **存在于** CSR 的结构中（带内零值不丢弃）");
        c.Check(SameBits(got, 0.0), "带内的 0 的值逐字节为 0");
        // 带外的 (0, 3) 仍**不在**结构里（结构性零）
        const bool absent = !CsrLookup(m, 0, 3, &got);
        c.Check(absent, "带外位置不在 CSR 的结构中（结构性零）");
        XmSparse_MatrixFree(&m);
        XmSparse_BandFree(&b);
    }

    // ② ±Inf 允许且逐位往返（`Near` 对 Inf 不适用（|Inf-Inf| = NaN）⇒ 只用字节判据）
    {
        XmSparseBand b = {};
        if (!XM_SUCCEEDED(XmSparse_BandAlloc(&b, rows, cols, lower, upper))) {
            c.Check(false, "Inf 用例的带状分配成功");
            return;
        }
        const double inf = std::numeric_limits<double>::infinity();
        c.Check(Xm_IsInf(inf), "测试自校验：+Inf 构造成功");
        c.Status(XmSparse_BandSet(&b, 0, 0, inf), XM_OK, "写入 +Inf 合法（03 篇 §5.1）");
        c.Status(XmSparse_BandSet(&b, 1, 1, -inf), XM_OK, "写入 -Inf 合法（03 篇 §5.1）");
        int64_t required = 0;
        c.Status(XmSparse_BandToCsrAsk(&b, XM_INDEX_I64, &required, nullptr), XM_OK,
                 "Inf 用例的 Ask 段成功");
        XmSparseMatrix m = {};
        if (!MakeCsr(&m, rows, cols, required, XM_INDEX_I64)) {
            c.Check(false, "Inf 用例的目标 CSR 预分配成功");
            XmSparse_BandFree(&b);
            return;
        }
        int64_t written = 0;
        c.Status(XmSparse_BandToCsr(&b, &m, &written), XM_OK, "Inf 用例的转换成功");
        double got = 0.0;
        c.Check(CsrLookup(m, 0, 0, &got) && SameBits(got, inf), "+Inf 逐字节往返");
        c.Check(CsrLookup(m, 1, 1, &got) && SameBits(got, -inf), "-Inf 逐字节往返");
        XmSparse_MatrixFree(&m);
        XmSparse_BandFree(&b);
    }

    // ③ NaN ⇒ 判坏参数（源结构非法 ⇒ 转换入口拒绝），且**不写出参**
    {
        XmSparseBand b = {};
        if (!XM_SUCCEEDED(XmSparse_BandAlloc(&b, rows, cols, lower, upper))) {
            c.Check(false, "NaN 用例的带状分配成功");
            return;
        }
        const double nan = std::numeric_limits<double>::quiet_NaN();
        c.Check(Xm_IsNaN(nan), "测试自校验：NaN 构造成功");
        c.Status(XmSparse_BandSet(&b, 1, 1, nan), XM_BAD_PARAM, "写入 NaN 判坏参数");
        // 手工塞一个 NaN 进带缓冲（绕过 Set 的校验 ⇒ 结构内容非法）
        b.data[0] = nan;
        int64_t required = 0;
        int64_t sentinel = 0;
        FillSentinelI64(&sentinel);
        FillSentinelI64(&required);
        c.Status(XmSparse_BandToCsrAsk(&b, XM_INDEX_I64, &required, nullptr), XM_BAD_PARAM,
                 "带内含 NaN ⇒ Ask 段判坏参数");
        c.Check(std::memcmp(&required, &sentinel, sizeof(int64_t)) == 0,
                "Ask 段失败时需求数出参逐字节未动");
        XmSparseMatrix m = {};
        if (!MakeCsr(&m, rows, cols, 16, XM_INDEX_I64)) {
            c.Check(false, "NaN 用例的目标 CSR 预分配成功");
            XmSparse_BandFree(&b);
            return;
        }
        const CsrSnapshot before = SnapshotCsr(m);
        int64_t written = 0;
        FillSentinelI64(&written);
        c.Status(XmSparse_BandToCsr(&b, &m, &written), XM_BAD_PARAM,
                 "带内含 NaN ⇒ 转换段判坏参数");
        c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                "转换段失败时 written 出参逐字节未动");
        c.Check(before.SameAs(SnapshotCsr(m)), "转换段失败时目标 CSR 逐字节未动");
        XmSparse_MatrixFree(&m);
        XmSparse_BandFree(&b);
    }
}

/// 失败路径：两段式契约（`XM_OVERFLOW` 写需求数；其余失败不写出参）
void RunFailurePaths(xmt::Case& c)
{
    const int64_t rows   = 5;
    const int64_t cols   = 5;
    const int64_t lower  = 1;
    const int64_t upper  = 1;

    const int64_t ri[4] = {0, 1, 2, 3};
    const int64_t ci[4] = {0, 1, 2, 3};
    const double  vv[4] = {1.0, 2.0, 3.0, 4.0};
    const RefDense d = RefDenseFromTriples(rows, cols, ri, ci, vv, 4);

    XmSparseBand b = {};
    if (!BuildBand(&b, rows, cols, lower, upper, d)) {
        c.Check(false, "失败路径用例的带状构造成功");
        return;
    }
    int64_t required = 0;
    c.Status(XmSparse_BandToCsrAsk(&b, XM_INDEX_I64, &required, nullptr), XM_OK,
             "失败路径用例的 Ask 段成功");
    const std::vector<unsigned char> srcBefore = DoubleBytes(b.data, b.ld * (lower + upper + 1));

    // ① 容量不足 ⇒ `XM_OVERFLOW` + **写需求数** + 目标与源**逐字节不变**
    {
        XmSparseMatrix m = {};
        if (!MakeCsr(&m, rows, cols, required - 1, XM_INDEX_I64)) {
            c.Check(false, "溢出用例的目标 CSR 预分配成功");
        } else {
            const CsrSnapshot before = SnapshotCsr(m);
            int64_t written = 0;
            FillSentinelI64(&written);
            c.Status(XmSparse_BandToCsr(&b, &m, &written), XM_OVERFLOW,
                     "目标容量不足 ⇒ 报 XM_OVERFLOW");
            c.Check(written == required, "XM_OVERFLOW 时 written 写**需求数**");
            c.Check(before.SameAs(SnapshotCsr(m)), "XM_OVERFLOW 时目标 CSR 逐字节未动");
            c.Check(srcBefore == DoubleBytes(b.data, b.ld * (lower + upper + 1)),
                    "XM_OVERFLOW 时源带缓冲逐字节未动");
            XmSparse_MatrixFree(&m);
        }
    }

    // ② 空指针 ⇒ 判坏参数，且 `written` 逐字节未动
    {
        XmSparseMatrix m = {};
        if (MakeCsr(&m, rows, cols, required, XM_INDEX_I64)) {
            int64_t written = 0;
            int64_t sentinel = 0;
            FillSentinelI64(&sentinel);
            FillSentinelI64(&written);
            c.Status(XmSparse_BandToCsr(nullptr, &m, &written), XM_BAD_PARAM, "源为空 ⇒ 判坏参数");
            c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                    "源为空时 written 出参逐字节未动");
            c.Status(XmSparse_BandToCsr(&b, nullptr, &written), XM_BAD_PARAM, "目标为空 ⇒ 判坏参数");
            c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                    "目标为空时 written 出参逐字节未动");
            c.Status(XmSparse_BandToCsr(&b, &m, nullptr), XM_BAD_PARAM, "written 为空 ⇒ 判坏参数");
            XmSparse_MatrixFree(&m);
        }
    }

    // ③ 目标格式不是 CSR ⇒ `XM_UNSUPPORTED`
    {
        XmSparseMatrix m = {};
        if (XM_SUCCEEDED(XmSparse_MatrixAlloc(&m, XM_SPARSE_CSC, rows, cols, required,
                                             XM_INDEX_I64))) {
            int64_t written = 0;
            FillSentinelI64(&written);
            int64_t sentinel = 0;
            FillSentinelI64(&sentinel);
            c.Status(XmSparse_BandToCsr(&b, &m, &written), XM_UNSUPPORTED,
                     "目标格式不是 CSR ⇒ 报 XM_UNSUPPORTED");
            c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                    "目标格式不对时 written 出参逐字节未动");
            XmSparse_MatrixFree(&m);
        }
    }

    // ④ 维度不匹配 ⇒ 判坏参数
    {
        XmSparseMatrix m = {};
        if (MakeCsr(&m, rows + 1, cols, required, XM_INDEX_I64)) {
            int64_t written = 0;
            int64_t sentinel = 0;
            FillSentinelI64(&sentinel);
            FillSentinelI64(&written);
            c.Status(XmSparse_BandToCsr(&b, &m, &written), XM_BAD_PARAM, "维度不匹配 ⇒ 判坏参数");
            c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                    "维度不匹配时 written 出参逐字节未动");
            XmSparse_MatrixFree(&m);
        }
    }

    // ⑤ 目标的行指针 / 列索引缓冲长度不足 ⇒ 判坏参数
    {
        XmSparseMatrix m = {};
        if (MakeRawCsr(&m, rows, cols, rows, required, required, true, XM_INDEX_I64)) {
            int64_t written = 0;
            int64_t sentinel = 0;
            FillSentinelI64(&sentinel);
            FillSentinelI64(&written);
            c.Status(XmSparse_BandToCsr(&b, &m, &written), XM_BAD_PARAM,
                     "目标行指针缓冲长度不足 ⇒ 判坏参数");
            c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                    "行指针不足时 written 出参逐字节未动");
            XmSparse_MatrixFree(&m);
        }
    }
    {
        XmSparseMatrix m = {};
        if (MakeRawCsr(&m, rows, cols, rows + 1, required - 1, required, true, XM_INDEX_I64)) {
            int64_t written = 0;
            int64_t sentinel = 0;
            FillSentinelI64(&sentinel);
            FillSentinelI64(&written);
            c.Status(XmSparse_BandToCsr(&b, &m, &written), XM_BAD_PARAM,
                     "目标列索引缓冲长度不足 ⇒ 判坏参数");
            c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                    "列索引不足时 written 出参逐字节未动");
            XmSparse_MatrixFree(&m);
        }
    }

    // ⑥ "有值 / 仅结构"状态不一致 ⇒ 判坏参数
    {
        XmSparseMatrix m = {};
        if (MakeRawCsr(&m, rows, cols, rows + 1, required, required, false, XM_INDEX_I64)) {
            int64_t written = 0;
            int64_t sentinel = 0;
            FillSentinelI64(&sentinel);
            FillSentinelI64(&written);
            c.Status(XmSparse_BandToCsr(&b, &m, &written), XM_BAD_PARAM,
                     "目标仅结构而源带值 ⇒ 状态不一致，判坏参数");
            c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                    "状态不一致时 written 出参逐字节未动");
            XmSparse_MatrixFree(&m);
        }
    }

    // ⑦ 源结构非法（`structSize` 不匹配）⇒ 判坏参数
    {
        XmSparseBand bad = b;
        bad.structSize   = kStructSentinel;
        XmSparseMatrix m = {};
        if (MakeCsr(&m, rows, cols, required, XM_INDEX_I64)) {
            const CsrSnapshot before = SnapshotCsr(m);
            int64_t written = 0;
            int64_t sentinel = 0;
            FillSentinelI64(&sentinel);
            FillSentinelI64(&written);
            c.Status(XmSparse_BandToCsr(&bad, &m, &written), XM_BAD_PARAM,
                     "源结构非法（structSize 不匹配）⇒ 判坏参数");
            c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                    "源结构非法时 written 出参逐字节未动");
            c.Check(before.SameAs(SnapshotCsr(m)), "源结构非法时目标 CSR 逐字节未动");
            XmSparse_MatrixFree(&m);
        }
    }

    // ⑧ Ask 段的负路径：非法索引宽度 / 空出参 ⇒ 判坏参数且需求数未动
    {
        int64_t need = 0;
        int64_t sentinel = 0;
        FillSentinelI64(&sentinel);
        FillSentinelI64(&need);
        // ⚠ 非法枚举值**运行期**构造（编译期强转会被 -Wconversion 当越界拒掉）
        // ⇒ 越界构造收进 `AskWithInvalidIndexType`（只关该函数内的 enum 消毒器；
        //   理由见该函数的说明）⇒ 本函数的两条断言**原样保留**、一条不减。
        c.Status(AskWithInvalidIndexType(&b, &need),
                 XM_BAD_PARAM, "Ask 段的索引宽度非法 ⇒ 判坏参数");
        c.Check(std::memcmp(&need, &sentinel, sizeof(int64_t)) == 0,
                "Ask 段失败时需求数出参逐字节未动");
        FillSentinelI64(&need);
        c.Status(XmSparse_BandToCsrAsk(&b, XM_INDEX_I64, nullptr, nullptr), XM_BAD_PARAM,
                 "Ask 段的 requiredNnz 为空 ⇒ 判坏参数");
        c.Status(XmSparse_BandToCsrAsk(nullptr, XM_INDEX_I64, &need, nullptr), XM_BAD_PARAM,
                 "Ask 段的源为空 ⇒ 判坏参数");
        c.Check(std::memcmp(&need, &sentinel, sizeof(int64_t)) == 0,
                "Ask 段源为空时需求数出参逐字节未动");
    }

    XmSparse_BandFree(&b);

    // ⑨ 块稀疏侧的同款负路径（容量不足 ⇒ OVERFLOW + 写需求数；状态不一致 ⇒ 坏参数）
    {
        const int64_t br = 2;
        const int64_t bc = 2;
        const BlockSpec specs[1] = {{0, 0}};
        XmSparseBsr s = {};
        if (BuildBsr(&s, br, bc, 4, 4, specs, 1, RefDenseFromTriples(4, 4, ri, ci, vv, 4))) {
            int64_t need = 0;
            c.Status(XmSparse_BsrToCsrAsk(&s, XM_INDEX_I64, &need, nullptr), XM_OK,
                     "块稀疏侧的 Ask 段成功");
            XmSparseMatrix m = {};
            if (MakeCsr(&m, 4, 4, need - 1, XM_INDEX_I64)) {
                const CsrSnapshot before = SnapshotCsr(m);
                int64_t written = 0;
                FillSentinelI64(&written);
                c.Status(XmSparse_BsrToCsr(&s, &m, &written), XM_OVERFLOW,
                         "块稀疏：目标容量不足 ⇒ 报 XM_OVERFLOW");
                c.Check(written == need, "块稀疏：XM_OVERFLOW 时 written 写需求数");
                c.Check(before.SameAs(SnapshotCsr(m)), "块稀疏：XM_OVERFLOW 时目标 CSR 逐字节未动");
                XmSparse_MatrixFree(&m);
            }
            XmSparseMatrix m2 = {};
            if (MakeRawCsr(&m2, 4, 4, 5, need, need, false, XM_INDEX_I64)) {
                int64_t written = 0;
                int64_t sentinel = 0;
                FillSentinelI64(&sentinel);
                FillSentinelI64(&written);
                c.Status(XmSparse_BsrToCsr(&s, &m2, &written), XM_BAD_PARAM,
                         "块稀疏：目标仅结构而源带值 ⇒ 状态不一致，判坏参数");
                c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                        "块稀疏：状态不一致时 written 出参逐字节未动");
                XmSparse_MatrixFree(&m2);
            }
            XmSparse_BsrFree(&s);
        }
    }
}

/// 确定性：同一源转换两次 ⇒ 目标**逐字节相同**
void RunDeterminism(xmt::Case& c)
{
    const int64_t rows = 6;
    const int64_t cols = 6;
    const int64_t ri[6] = {0, 1, 2, 3, 4, 5};
    const int64_t ci[6] = {0, 1, 2, 3, 4, 5};
    const double  vv[6] = {1.5, -2.5, 3.5, -4.5, 5.5, -6.5};
    const RefDense d = RefDenseFromTriples(rows, cols, ri, ci, vv, 6);

    XmSparseBand b = {};
    if (!BuildBand(&b, rows, cols, 1, 1, d)) {
        c.Check(false, "确定性用例的带状构造成功");
        return;
    }
    int64_t required = 0;
    c.Status(XmSparse_BandToCsrAsk(&b, XM_INDEX_I64, &required, nullptr), XM_OK,
             "确定性用例的 Ask 段成功");

    XmSparseMatrix m1 = {};
    XmSparseMatrix m2 = {};
    if (MakeCsr(&m1, rows, cols, required, XM_INDEX_I64) &&
        MakeCsr(&m2, rows, cols, required, XM_INDEX_I64)) {
        int64_t w1 = 0;
        int64_t w2 = 0;
        c.Status(XmSparse_BandToCsr(&b, &m1, &w1), XM_OK, "确定性用例的第一次转换成功");
        c.Status(XmSparse_BandToCsr(&b, &m2, &w2), XM_OK, "确定性用例的第二次转换成功");
        c.Check(w1 == w2, "两次转换写入的非零元个数相同");
        const CsrSnapshot s1 = SnapshotCsr(m1);
        const CsrSnapshot s2 = SnapshotCsr(m2);
        c.Check(s1.SameAs(s2), "两次转换的目标 CSR **逐字节相同**（位级可复现）");
    }
    // 连续多次转换 ⇒ 结果恒定
    {
        bool stable = true;
        XmSparseMatrix m = {};
        if (MakeCsr(&m, rows, cols, required, XM_INDEX_I64)) {
            int64_t w = 0;
            // ⚠ 基准快照必须取自**已转换**的目标（未转换的目标是全零缓冲）
            if (!XM_SUCCEEDED(XmSparse_BandToCsr(&b, &m, &w))) {
                c.Check(false, "确定性用例的基准转换成功");
            }
            const CsrSnapshot first = SnapshotCsr(m);
            for (int iter = 0; iter < 50; ++iter) {
                XmSparseMatrix t = {};
                if (!MakeCsr(&t, rows, cols, required, XM_INDEX_I64)) {
                    stable = false;
                    break;
                }
                int64_t tw = 0;
                if (!XM_SUCCEEDED(XmSparse_BandToCsr(&b, &t, &tw))) {
                    stable = false;
                }
                if (!SnapshotCsr(t).SameAs(first)) {
                    stable = false;
                }
                XmSparse_MatrixFree(&t);
            }
            c.Check(stable, "连续 50 次转换的目标 CSR 恒逐字节相同");
            XmSparse_MatrixFree(&m);
        }
    }
    XmSparse_MatrixFree(&m1);
    XmSparse_MatrixFree(&m2);
    XmSparse_BandFree(&b);
}

/// 触发 A-192 的**极端行数**（`INT64_MAX / 8`；与 W-N6d 的 `kHugeDim` 同值）
/// @note `(rows + 1) * 8 = INT64_MAX + 1` ⇒ 目标行指针的字节数溢出 ⇒ `_Ask`
///       段的提前判定（上一波）恰在此维度触发 ⇒ 本波关注的**转换段**在同一维度
///       上必须同样**立即**给出判定。
/// @note 这是**纯 `int64_t` 参数** ⇒ 夹具零成本（带缓冲只有 9 个元素；行数不
///       进入带缓冲的长度）⇒ 不必注入分配器、也不必真造天文数字内存。
constexpr int64_t kExtremeDim = 1152921504606846975LL;   // = INT64_MAX / 8

/// 极端维度的**判定点可达性**（26 篇 A-192）：转换段在「行数 = `INT64_MAX/8`」
/// 上必须**立即**给出判定（不得先跑完 `rows` 轮）
/// @note **主判据是逻辑判据**（R5）：按行累加的实现在此维度**不会返回** ⇒
///       断言能完成即证明判定点已被触达；需求数 8 是**手算可核**的常量 ⇒ 值的
///       判据也是确定性的（不依赖任何计时）。
void RunExtremeDimension(xmt::Case& c)
{
    // ── ① 带状：极端行数 ⇒ 判定立即到达（需求数 = 8，手算可核）────────────
    // 源：3 列、下带 1 / 上带 1 的带；带内共 **8** 个位置：
    //   (0,0) (0,1) (1,0) (1,1) (1,2) (2,1) (2,2) (3,2)
    // （i ≥ 4 起带内为空 ⇒ 行数再大也不加位置 ⇒ 需求数与行数无关）
    // ⚠ 带缓冲只有 `diags * ld = 3 * 3 = 9` 个元素 ⇒ 极端维度是**零成本**的。
    XmSparseBand band = {};
    if (!XM_SUCCEEDED(XmSparse_BandAlloc(&band, kExtremeDim, 3, 1, 1))) {
        c.Check(false, "极端维度用例的带状分配成功");
        return;
    }
    {
        const std::vector<unsigned char> srcBefore =
            DoubleBytes(band.data, band.ld * (band.lower + band.upper + 1));
        // 目标：行数 / 列数与源一致（维度判据要过），行指针与列索引缓冲**故意
        // 不足**，容量 1 < 需求数 8 ⇒ 应报 `XM_OVERFLOW` 并写需求数。
        XmSparseMatrix m = {};
        if (!MakeRawCsr(&m, kExtremeDim, 3, 1, 1, 1, true, XM_INDEX_I64)) {
            c.Check(false, "极端维度用例的目标 CSR 构造成功");
            XmSparse_BandFree(&band);
            return;
        }
        const CsrSnapshot before = SnapshotCsr(m);
        int64_t written = 0;
        int64_t sentinel = 0;
        FillSentinelI64(&sentinel);
        FillSentinelI64(&written);
        c.Status(XmSparse_BandToCsr(&band, &m, &written), XM_OVERFLOW,
                 "极端行数：目标容量不足 ⇒ 立即报 XM_OVERFLOW（不再跑 rows 轮）");
        c.Check(written == 8, "极端行数：XM_OVERFLOW 时 written 写需求数 8（带内位置数）");
        c.Check(before.SameAs(SnapshotCsr(m)), "极端行数：XM_OVERFLOW 时目标 CSR 逐字节未动");
        c.Check(srcBefore == DoubleBytes(band.data, band.ld * (band.lower + band.upper + 1)),
                "极端行数：XM_OVERFLOW 时源带缓冲逐字节未动");
        XmSparse_MatrixFree(&m);
    }
    {
        // ② 同一极端源 + 目标行指针缓冲不足 ⇒ 落到形状 / 缓冲判据 ⇒
        //    判坏参数，且**一个出参都不写**（22 篇 §3.1）。
        XmSparseMatrix m = {};
        if (MakeRawCsr(&m, kExtremeDim, 3, 1, 1, 8, true, XM_INDEX_I64)) {
            const CsrSnapshot before = SnapshotCsr(m);
            int64_t written = 0;
            int64_t sentinel = 0;
            FillSentinelI64(&sentinel);
            FillSentinelI64(&written);
            c.Status(XmSparse_BandToCsr(&band, &m, &written), XM_BAD_PARAM,
                     "极端行数：目标行指针缓冲不足 ⇒ 判坏参数");
            c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                    "极端行数：失败时 written 出参逐字节未动");
            c.Check(before.SameAs(SnapshotCsr(m)), "极端行数：失败时目标 CSR 逐字节未动");
            XmSparse_MatrixFree(&m);
        }
    }
    {
        // ③ `_Ask` 段的**阴性对照**：上一波的提前判定在本维度仍**立即**生效
        //    （`XM_BAD_PARAM` + 两个需求数出参逐字节未动）⇒ 本波**未改**
        //    `_Ask` 段 ⇒ 上一波的读数仍可归因。
        int64_t reqNnz  = 0;
        int64_t reqByte = 0;
        int64_t sentinel = 0;
        FillSentinelI64(&sentinel);
        FillSentinelI64(&reqNnz);
        FillSentinelI64(&reqByte);
        c.Status(XmSparse_BandToCsrAsk(&band, XM_INDEX_I64, &reqNnz, &reqByte), XM_BAD_PARAM,
                 "阴性对照：Ask 段在极端行数上仍立即判坏参数（提前判定未被本波改动）");
        c.Check(std::memcmp(&reqNnz, &sentinel, sizeof(int64_t)) == 0,
                "阴性对照：Ask 段失败时需求数出参逐字节未动");
        c.Check(std::memcmp(&reqByte, &sentinel, sizeof(int64_t)) == 0,
                "阴性对照：Ask 段失败时字节数出参逐字节未动");
    }
    XmSparse_BandFree(&band);

    // ── ④ 块稀疏：极端逻辑行数 ⇒ **结构校验阶段**即被拒（阴性结论）────────
    // ★ 与带状的**根本差别**：`XmSparse_ValidateBsr` 要求
    //   `rowPtr.count == ceil(logicalRows / blockRows) + 1` ⇒ 块行数被**源结构
    //   已提交的行指针缓冲**钉死 ⇒ 逻辑行数这一维度**不可**触发 A-192 的挂起
    //   （带状的 `rows` 是自由参数 ⇒ 才是缺口）。
    {
        XmSparseBsr s = {};
        s.structSize  = sizeof(XmSparseBsr);
        s.blockRows   = 1;
        s.blockCols   = 1;
        s.logicalRows = kExtremeDim;
        s.logicalCols = 1;
        s.nnzBlocks   = 0;
        int64_t rowPtrBuf[2] = {0, 0};
        int64_t colIdxBuf[1] = {0};
        s.rowPtr.data     = rowPtrBuf;
        s.rowPtr.count    = 2;
        s.rowPtr.indexType = XM_INDEX_I64;
        s.rowPtr.owned    = 0;
        s.colIdx.data     = colIdxBuf;
        s.colIdx.count    = 1;
        s.colIdx.indexType = XM_INDEX_I64;
        s.colIdx.owned    = 0;
        s.blockValues     = nullptr;
        s.blockValuesOwned = 0;

        XmSparseMatrix m = {};
        if (MakeRawCsr(&m, kExtremeDim, 1, 1, 1, 1, true, XM_INDEX_I64)) {
            int64_t written = 0;
            int64_t sentinel = 0;
            FillSentinelI64(&sentinel);
            FillSentinelI64(&written);
            c.Status(XmSparse_BsrToCsr(&s, &m, &written), XM_BAD_PARAM,
                     "块稀疏：极端逻辑行数在结构校验阶段即被拒（块行指针长度不匹配）");
            c.Check(std::memcmp(&written, &sentinel, sizeof(int64_t)) == 0,
                    "块稀疏：极端逻辑行数失败时 written 出参逐字节未动");
            XmSparse_MatrixFree(&m);
        }
    }

    // ── ⑤ 闭式（转换段内部）与行主序（`_Ask` 段）**逐值相等** ────────────────
    // 两段式契约：调用方按 `_Ask` 段的需求数预分配 ⇒ 两者必须给同一个数。
    // 判据：① 测试侧**双循环**参照；② `_Ask` 段（行主序）；③ 转换段内部
    //      （用**容量边界**逼出来：容量 = 需求数 − 1 ⇒ 必报 `XM_OVERFLOW`
    //      且 `written` == 需求数 ⇒ 内部需求数被**精确**钉死）。
    {
        struct Shape {
            int64_t rows;
            int64_t cols;
            int64_t lower;
            int64_t upper;
        };
        const Shape shapes[] = {
            {1, 1, 0, 0},  {2, 3, 0, 0},  {3, 3, 1, 1},  {5, 8, 2, 3}, {6, 8, 2, 3},
            {4, 2, 1, 0},  {4, 2, 0, 1},  {10, 2, 3, 3}, {2, 10, 0, 0}, {7, 7, 6, 6},
            {3, 3, 5, 5},  {1, 1, 3, 3},  {1, 4, 0, 2},  {2, 2, 0, 5}, {4, 1, 2, 0},
        };
        const size_t nshape = sizeof(shapes) / sizeof(shapes[0]);
        bool allEqual = true;
        for (size_t s = 0; s < nshape; ++s) {
            const Shape sh = shapes[s];
            XmSparseBand b = {};
            if (!XM_SUCCEEDED(XmSparse_BandAlloc(&b, sh.rows, sh.cols, sh.lower, sh.upper))) {
                allEqual = false;
                continue;
            }
            // 参照 ①：测试侧双循环（独立于被测的两条路径）
            int64_t refArea = 0;
            for (int64_t i = 0; i < sh.rows; ++i) {
                for (int64_t j = 0; j < sh.cols; ++j) {
                    if (RefInBand(i, j, sh.lower, sh.upper)) {
                        ++refArea;
                    }
                }
            }
            // 参照 ②：`_Ask` 段（行主序逐行累加 —— 本波**未改**的路径）
            int64_t askNnz = 0;
            const XmStatus ast = XmSparse_BandToCsrAsk(&b, XM_INDEX_I64, &askNnz, nullptr);
            if (!XM_SUCCEEDED(ast) || (askNnz != refArea)) {
                allEqual = false;
            }
            // 被测：转换段内部的需求数（闭式）—— 用**容量 = `_Ask` 段的需求数**
            // 的目标**逼出来：容量刚好够 ⇒ 转换**成功**且 `written` == 需求数 ⇒
            // 转换段的需求数被**精确**钉死（偏大 ⇒ 报溢出；偏小 ⇒ `written` 偏小）。
            // ★ 容量取 `askNnz`（而不是 `askNnz - 1`）⇒ 即使实现被改坏（需求数
            //   偏小）也**不会写溢出**目标缓冲 ⇒ 变异体表现为**干净的 failed>0**，
            //   而不是堆损坏（后者会把"判据失效"与"实现有 bug"混在一起）。
            XmSparseMatrix m = {};
            if (MakeCsr(&m, sh.rows, sh.cols, askNnz, XM_INDEX_I64)) {
                int64_t written = 0;
                FillSentinelI64(&written);
                const XmStatus cst = XmSparse_BandToCsr(&b, &m, &written);
                // ⚠ `XM_OVERFLOW` **不是** `XM_SUCCEEDED`（只有 `XM_OK` 才是）⇒
                //   这里判**具体状态码**，不能判"成功"。
                if ((cst != XM_OK) || (written != askNnz)) {
                    allEqual = false;
                }
                XmSparse_MatrixFree(&m);
            } else {
                allEqual = false;
            }
            XmSparse_BandFree(&b);
        }
        c.Check(allEqual,
                "等价族（15 个形状）：转换段需求数（闭式）== `_Ask` 段需求数（行主序）"
                " == 测试侧双循环参照");
    }
}

/// **既有契约未被本波改动**：`XM_SPARSE_BAND` / `XM_SPARSE_BSR` 在 `XmSparseMatrix`
/// 中**仍**返回 `XM_UNSUPPORTED`（本波只加"独立结构 → CSR"的转换入口）
void RunUnchangedContract(xmt::Case& c)
{
    XmSparseMatrix m = {};
    c.Status(XmSparse_MatrixAlloc(&m, XM_SPARSE_BAND, 4, 4, 4, XM_INDEX_I64), XM_UNSUPPORTED,
             "XM_SPARSE_BAND 在 XmSparseMatrix 中仍报 XM_UNSUPPORTED");
    c.Check(m.rowPtr.data == nullptr, "XM_SPARSE_BAND 被拒后不留半成品");
    m.kind = XM_SPARSE_BSR;   // 预置一个 kind ⇒ 被拒后应**保持不变**
    c.Status(XmSparse_MatrixAlloc(&m, XM_SPARSE_BSR, 4, 4, 4, XM_INDEX_I64), XM_UNSUPPORTED,
             "XM_SPARSE_BSR 在 XmSparseMatrix 中仍报 XM_UNSUPPORTED");
    c.Check(m.rowPtr.data == nullptr, "XM_SPARSE_BSR 被拒后不留半成品");
    c.Check(m.kind == XM_SPARSE_BSR, "被拒后 kind 保持调用方的原值（未改写）");
}

} /* namespace */

/* 入口符号带 C 链接：与 tests/Unit/Main.cpp 里 `extern "C"` 声明同规格
 * （本套件是**新增**项，登记名 `SparseBandBsrConvert`；`SparseBandBsr` 槽位已由
 * 第一批第二波的真实套件占用 ⇒ 本套件**不是**对它的替换）。 */
extern "C" int XmTest_SparseBandBsrConvert_Run(void)
{
    xmt::Case c;
    c.Check(RefSelfCheck(), "参照侧自校验通过（判据自身可靠）");
    RunBandToCsr(c);
    RunBsrToCsr(c);
    RunZeroInfNaN(c);
    RunFailurePaths(c);
    RunDeterminism(c);
    RunExtremeDimension(c);
    RunUnchangedContract(c);
    return c.Report("SparseBandBsrConvert");
}
