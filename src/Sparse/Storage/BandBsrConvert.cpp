/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BandBsrConvert.cpp
 *  模块:   sparse（L4 稀疏与图） / storage（带状 / 块稀疏 → CSR 的格式转换）
 *  职责:   带状与块稀疏转 CSR 的两段式转换（需求量查询 + 转换本体）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 转换是位精确搬运，不是数值运算**：本 TU 只做"把元素从一种布局搬到
 *      另一种布局"—— 不做任何算术、不做任何舍入 ⇒ 误差**恒为 0** ⇒ 目标 CSR 的
 *      每个元素与源元素**逐元素位模式相等**（03 篇 §8 范式 1 的「位精确搬运」
 *      先例：误差恒 0 ⇒ 两种签名形态都合法；本库与既有的 `XmSparse_Convert` /
 *      `XmSparse_CsrToCoo` 同款 ⇒ **不带 `XmErrBound` 出参**）。
 *
 *      **R2 带内零值不丢弃**：带状存储在带上是**稠密**的 ⇒ 源里"这个位置存在
 *      但值是 0"是一条**结构事实**，不是"没有这个元" ⇒ 转换收录**全部带内位置**。
 *      丢弃零值需要"值 == 0"的浮点相等判断（22 篇 §4 禁之）⇒ 本库**不丢**。
 *      ⇒ 带状 → CSR 的 `nnz` == **带内位置数**（不是"值非零的个数"）。
 *
 *      **R3 块稀疏的"未存块"与"块内的 0"是两件事**：未存块是**结构性零**（该块
 *      根本不在索引里）⇒ 不进入目标 CSR；已存块**内部**的 0 是该块的一个元素
 *      ⇒ **进入**目标 CSR。⇒ 目标 `nnz` = **已存块覆盖的逻辑位置数**。
 *
 *      **R4 尾部残块的填充部分不是矩阵元素**：已存块按**完整块尺寸**分配，超出
 *      `logicalRows` / `logicalCols` 的部分是**填充**（恒 0）⇒ 转换**不收录**
 *      （08 篇 §2.2 的填充语义）。
 *
 *      **R5 两段式与失败契约**：需求数由本库算（调用方算不出来：带状要按行数
 *      区间求和，块稀疏要按块覆盖面积求和）⇒ 提供 `Ask` 段；转换段在目标容量
 *      不足时返回 `XM_OVERFLOW` 并在 `written` **写需求数**；**其余一切失败不写
 *      任何出参**（22 篇 §3.1）—— 目标 CSR 与源结构在失败时**逐字节不变**。
 *
 *      **R6 编号不变**：转换**不重排**、不重编号（08 篇 §4.4 前提 2）⇒ 转换前后
 *      非零元位置逐位相同；目标每行的列索引**严格升序**（`dst->sorted = 1`）——
 *      带状按行递增扫描天然升序；块稀疏靠"块行内块列索引严格升序 + 块列区间
 *      互不相交"保证升序（`XmSparse_ValidateBsr` 已把这条钉死）。
 *
 *      **R7 查询入口也必须「先算、后写」**：两个 `Ask` 入口是**纯查询**（不分配
 *      目标缓冲），但它们后面都有一段**可能失败**的字节数估算（`TargetBytes` →
 *      `CheckedBytes` 的乘积溢出判 `XM_BAD_PARAM`）。公共头写明「`requiredNnz`
 *      失败时不写」（22 篇 §3.1）⇒ ⇒ 两个出参**必须**排在**最后一个失败点之后**。
 *      此前实现先把 `*requiredNnz` 写掉、再做可能失败的估算 ⇒ 失败路径已改写
 *      出参 ⇒ 与公共头的承诺相悖（**既有缺陷**，本波由 W-N5h 全层扫描发现、
 *      负责人订正）。行指针字节数只依赖行数与索引宽度 ⇒ **提前判定**，把"先跑完
 *      `BandNnz` / `BsrNnz` 再判溢出"变成"先判溢出"（状态码不变，只是快判）。
 *
 *      **R8 转换段的需求数按「对角线闭式」求和（不是按行累加）**：带状的**行数
 *      是自由参数**（不被任何缓冲长度钉死）⇒ 按行累加的工作量 = `rows` ⇒ 极端
 *      行数下**判定点不可达**（挂起数十分钟至数小时；26 篇 A-192）。而"带内
 *      位置数"按对角线 `d = i - j ∈ [-upper, lower]` 分组后求和 ⇒ 工作量 =
 *      **对角线条数**，它被**源结构已提交的带缓冲长度**钉死（`ld >= max(cols,
 *      diags)` ⇒ `缓冲长度 = diags * ld >= diags²` ⇒ `diags <= sqrt(缓冲长度)`）
 *      ⇒ 判定点**恒可达**。★ 两个算法数的是**同一个位置集合**（只差分组方式）
 *      ⇒ 总和逐值相等；所有项非负 ⇒ 溢出条件相同 ⇒ **状态码集合与写入语义零
 *      变更**（22 篇 §3.1：容量不足仍报 `XM_OVERFLOW` 并写需求数，其余失败仍
 *      一个出参都不写）。★ **本波只改转换段**：`_Ask` 段上一波刚收口（读数要可
 *      归因）⇒ 其代码路径一个字未动 ⇒ 两段的需求数**逐值相等**由断言锚 49 钉死。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、core/precision、sparse/formats
 *  导出:   XmSparse_BandToCsrAsk、XmSparse_BandToCsr、XmSparse_BsrToCsrAsk、
 *          XmSparse_BsrToCsr
 *  不变量: ① 成功时目标 CSR 的元素与源元素逐元素位模式相等；② 失败路径不写任何
 *          出参（`XM_OVERFLOW` 写需求数除外）；③ 带状 → CSR 的 nnz == 带内位置数；
 *          ④ 块稀疏 → CSR 的 nnz == 已存块覆盖的逻辑位置数；⑤ 目标每行列索引升序；
 *          ⑥ 查询入口失败时两个需求数出参都不写；⑦ 转换段的需求数与 `_Ask` 段
 *          **逐值相等**（闭式 vs 行主序 ⇒ 两段式契约成立）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev3  **转换段（第二段）的需求数改为按对角线闭式求和**
 *                        （`BandAreaByDiagonal`）⇒ 判定点的**到达代价**从
 *                        `O(rows)` 降到 `O(diags)`（`diags` = 对角线条数，被源
 *                        结构已提交的带缓冲长度钉死）⇒ 极端行数（`INT64_MAX/8`）
 *                        不再挂起（26 篇 A-192）。★ **状态码集合、写入语义、
 *                        公共头一字未改** ⇒ ABI 零漂移；★ `_Ask` 段代码路径未动
 *                        （W-N6d 读数仍可归因）⇒ 两段需求数的逐值相等性由断言
 *                        锚 49（`SparseBandBsrConvert` 套件）钉死。
 *      2026-10-25  rev2  两个 `Ask` 入口失败路径订正：把**可能失败**的字节数估算
 *                        （`TargetBytes` → `CheckedBytes` 乘积溢出判 `XM_BAD_PARAM`）
 *                        提到写调用方出参**之前** ⇒ 失败时 `requiredNnz` /
 *                        `requiredBytes` **一个字节都不写**（22 篇 §3.1；公共头本就
 *                        写明「失败时不写」⇒ 此前是**实现与承诺相悖**）；并把行指针
 *                        字节数的溢出判定**提前**到带内位置数遍历之前（状态码不变，
 *                        公共面零变更 ⇒ 无 ABI 影响）。
 *      2026-10-24  rev1  初版（L4 第三波：带状 / 块稀疏 → CSR 格式转换）
 *============================================================================*/
#include "XMath/Core/Precision.h"
#include "XMath/Sparse/Formats.h"

#include "Sparse/Internal/XmI_Sparse.h"

namespace {

/// 向上取整的商（n >= 0、d > 0 ⇒ **不溢出**：不用 (n + d - 1) / d）
int64_t CeilDiv(int64_t n, int64_t d)
{
    return (n / d) + (((n % d) != 0) ? 1 : 0);
}

/// 带溢出保护的加法
/// @note 成功写 *out；负因子或和溢出 ⇒ XM_BAD_PARAM（截断的和会让容量判据偏小）
XmStatus CheckedAdd(int64_t a, int64_t b, int64_t* out)
{
    if ((a < 0) || (b < 0)) {
        return XM_BAD_PARAM;
    }
    if (a > (INT64_MAX - b)) {
        return XM_BAD_PARAM;
    }
    *out = a + b;
    return XM_OK;
}

/// 带溢出保护的乘法
/// @note 成功写 *out；负因子或积溢出 ⇒ XM_BAD_PARAM
XmStatus CheckedMul(int64_t a, int64_t b, int64_t* out)
{
    if ((a < 0) || (b < 0)) {
        return XM_BAD_PARAM;
    }
    if ((a != 0) && (b > (INT64_MAX / a))) {
        return XM_BAD_PARAM;
    }
    *out = a * b;
    return XM_OK;
}

/// 目标侧的索引 + 值字节数（带溢出保护）
/// @note 成功写 *bytes；任一乘积或总和溢出 ⇒ XM_BAD_PARAM
XmStatus TargetBytes(int64_t outerLen, int64_t innerLen, int64_t indexWidth, int64_t* bytes)
{
    int64_t total = 0;
    int64_t part  = 0;
    XmStatus st   = xm::sparse::CheckedBytes(outerLen, indexWidth, &part);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckedAdd(total, part, &total);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = xm::sparse::CheckedBytes(innerLen, indexWidth, &part);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckedAdd(total, part, &total);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = xm::sparse::CheckedBytes(innerLen, 8, &part);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckedAdd(total, part, &total);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    *bytes = total;
    return XM_OK;
}

/* ── 带状 ─────────────────────────────────────────────────────────────────────*/

/// 带状第 `i` 行的列区间 `[jLo, jHi]`（闭区间；空行 ⇒ `jHi < jLo`）
/// @note 成功写 *jLo / *jHi；`i` 越界 ⇒ XM_BAD_PARAM
/// @note 带内条件是 `-upper <= i - j <= lower` ⇒ `j ∈ [i - lower, i + upper]`；
///       再与 `[0, cols - 1]` 取交 ⇒ 行内元素数 = `max(0, jHi - jLo + 1)`。
XmStatus BandRowRange(int64_t cols, int64_t lower, int64_t upper, int64_t i, int64_t* jLo,
                       int64_t* jHi)
{
    if ((i < 0) || (cols < 0)) {
        return XM_BAD_PARAM;
    }
    if (cols == 0) {
        *jLo = 0;
        *jHi = -1;   // 无列 ⇒ 空行
        return XM_OK;
    }
    // 下界：i - lower（避免 i - lower 在 i <= lower 时下溢）
    const int64_t lo = (i <= lower) ? 0 : (i - lower);
    // 上界：min(cols - 1, i + upper)；`room` 可为负（i > cols - 1 ⇒ 该行整行在矩阵右侧）
    const int64_t room = (cols - 1) - i;
    const int64_t hi   = (upper >= room) ? (cols - 1) : (i + upper);
    *jLo = lo;
    *jHi = hi;
    return XM_OK;
}

/// 带状矩阵的**带内位置数**（= 转 CSR 后的非零元个数）
/// @note 成功写 *nnz；累加溢出 ⇒ XM_BAD_PARAM
XmStatus BandNnz(int64_t rows, int64_t cols, int64_t lower, int64_t upper, int64_t* nnz)
{
    int64_t total = 0;
    for (int64_t i = 0; i < rows; ++i) {
        int64_t lo = 0;
        int64_t hi = 0;
        const XmStatus rst = BandRowRange(cols, lower, upper, i, &lo, &hi);
        if (!XM_SUCCEEDED(rst)) {
            return rst;
        }
        const int64_t cnt = (hi >= lo) ? (hi - lo + 1) : 0;
        const XmStatus ast = CheckedAdd(total, cnt, &total);
        if (!XM_SUCCEEDED(ast)) {
            return ast;
        }
    }
    *nnz = total;
    return XM_OK;
}

/// 带状矩阵的**带内位置数**（= 转 CSR 后的非零元个数）—— **按对角线闭式求和**
/// @note 与 `BandNnz`（行主序逐行累加）**逐值相等**：两者数的是**同一个位置
///       集合**（带内 = `-upper <= i - j <= lower`），只差**分组方式**（按行 vs
///       按对角线）⇒ 总和相等；且所有项非负 ⇒ **累加溢出条件相同**（总和超
///       `INT64_MAX`）⇒ 失败码与"失败不写出参"的语义**逐项相同**。
/// @note **轮数 = 对角线条数**（`lower + upper + 1`），**不是行数** ⇒ 行数（自由
///       参数，不被任何缓冲长度钉死）**不再进入工作量**；对角线条数则被**源结构
///       已提交的带缓冲长度**钉死（`ld >= max(cols, diags)` ⇒ `缓冲长度 =
///       diags * ld >= diags * diags` ⇒ `diags <= sqrt(缓冲长度)`）⇒ 工作量被
///       已提交内存钉死 ⇒ 极端行数下**判定点恒可达**（26 篇 A-192）。
/// @note 第 `d` 条对角线（`d = i - j`）上的位置数 = `max(0, min(rows, cols + d)
///       - max(0, d))`：`i` 取遍 `[max(0, d), min(rows - 1, cols - 1 + d)]`。
/// @note 成功写 *nnz；`cols + d` 或累加溢出 ⇒ XM_BAD_PARAM
XmStatus BandAreaByDiagonal(int64_t rows, int64_t cols, int64_t lower, int64_t upper, int64_t* nnz)
{
    if ((rows < 0) || (cols < 0) || (lower < 0) || (upper < 0)) {
        return XM_BAD_PARAM;
    }
    int64_t span = 0;
    int64_t diags = 0;
    XmStatus st = CheckedAdd(lower, upper, &span);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = CheckedAdd(span, 1, &diags);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    int64_t total = 0;
    for (int64_t k = 0; k < diags; ++k) {
        const int64_t d = k - upper;   // d ∈ [-upper, lower]（k <= lower + upper ⇒ 不溢出）
        int64_t cd = 0;
        if (d < 0) {
            cd = cols + d;             // `cols >= 0` 且 `d >= -upper` ⇒ 不下溢
        } else if (d > (INT64_MAX - cols)) {
            return XM_BAD_PARAM;       // `cols + d` 溢出（结构合法时不可达 ⇒ 仍护住）
        } else {
            cd = cols + d;
        }
        const int64_t lim  = (rows < cd) ? rows : cd;   // min(rows, cols + d)
        const int64_t base = (d > 0) ? d : 0;            // max(0, d)
        const int64_t cnt  = (lim > base) ? (lim - base) : 0;
        st = CheckedAdd(total, cnt, &total);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
    }
    *nnz = total;
    return XM_OK;
}

/* ── 块稀疏 ─────────────────────────────────────────────────────────────────*/

/// 块行 `br` 覆盖的**有效逻辑行数**（尾部残块只算落在矩阵内的行）
/// @note `br < ceil(logicalRows / blockRows)` ⇒ `br * blockRows < logicalRows` ⇒ 无溢出
int64_t BsrBlockRows(const XmSparseBsr& b, int64_t br)
{
    const int64_t room = b.logicalRows - (br * b.blockRows);
    return (room < b.blockRows) ? room : b.blockRows;
}

/// 块列 `bc` 覆盖的**有效逻辑列数**（尾部残块只算落在矩阵内的列）
/// @note `bc < ceil(logicalCols / blockCols)` ⇒ `bc * blockCols < logicalCols` ⇒ 无溢出
int64_t BsrBlockCols(const XmSparseBsr& b, int64_t bc)
{
    const int64_t room = b.logicalCols - (bc * b.blockCols);
    return (room < b.blockCols) ? room : b.blockCols;
}

/// 块稀疏矩阵的**已存块覆盖位置数**（= 转 CSR 后的非零元个数）
/// @note 成功写 *nnz；乘法或累加溢出 ⇒ XM_BAD_PARAM
XmStatus BsrNnz(const XmSparseBsr& b, int64_t* nnz)
{
    const int64_t blockRowCount = CeilDiv(b.logicalRows, b.blockRows);
    int64_t total = 0;
    for (int64_t br = 0; br < blockRowCount; ++br) {
        const int64_t rcount = BsrBlockRows(b, br);
        const int64_t beg     = xm::sparse::IndexGet(b.rowPtr, br);
        const int64_t end     = xm::sparse::IndexGet(b.rowPtr, br + 1);
        for (int64_t k = beg; k < end; ++k) {
            const int64_t bc     = xm::sparse::IndexGet(b.colIdx, k);
            const int64_t ccount = BsrBlockCols(b, bc);
            int64_t part = 0;
            XmStatus st  = CheckedMul(rcount, ccount, &part);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
            st = CheckedAdd(total, part, &total);
            if (!XM_SUCCEEDED(st)) {
                return st;
            }
        }
    }
    *nnz = total;
    return XM_OK;
}

/// 目标 CSR 的**形状与状态**检查（容量判据之外的全部前置条件）
/// @note 成功写 *required；失败一律不写任何出参
XmStatus CheckCsrTarget(const XmSparseMatrix* dst, int64_t rows, int64_t cols, int64_t required,
                        bool srcHasValues)
{
    if (dst->kind != XM_SPARSE_CSR) {
        return XM_UNSUPPORTED;    // 目标必须是 CSR
    }
    if ((dst->rows != rows) || (dst->cols != cols)) {
        return XM_BAD_PARAM;
    }
    if (dst->rowPtr.count < (rows + 1)) {
        return XM_BAD_PARAM;      // 行指针缓冲不足
    }
    if (dst->colIdx.count < required) {
        return XM_BAD_PARAM;      // 列索引缓冲不足
    }
    if (srcHasValues != (dst->values != nullptr)) {
        return XM_BAD_PARAM;      // "有值 / 仅结构"状态必须一致
    }
    return XM_OK;
}

} // namespace

// ── 公共入口 ─────────────────────────────────────────────────────────────────

XmStatus XmSparse_BandToCsrAsk(const XmSparseBand* b, XmIndexType type, int64_t* requiredNnz,
                                int64_t* requiredBytes)
{
    if ((b == nullptr) || (requiredNnz == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((type != XM_INDEX_I32) && (type != XM_INDEX_I64)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateBand(b);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    if (b->rows == INT64_MAX) {
        return XM_BAD_PARAM;      // 行指针长度 rows + 1 会溢出
    }
    const int64_t width = xm::sparse::IndexWidth(type);

    // ── 阶段一：完成**全部可能失败**的计算（此时两个出参一个字节都没写）────
    // 公共头写明「`requiredNnz` 失败时不写」（22 篇 §3.1：除 `XM_OVERFLOW` 写需求数
    // 外，其余失败一律不写）⇒ ⇒ 出参**必须**排在**最后一个失败点之后**。
    // （原实现先把 `*requiredNnz` 写掉、再做可能失败的 `TargetBytes` ⇒
    //   `CheckedBytes` 的乘积溢出判 `XM_BAD_PARAM` 时，失败路径已改写出参。）
    //
    // 行指针的字节数只依赖 `rows` 与索引宽度 ⇒ **提前判定**：否则 `rows` 极大时
    // 要先跑完 `BandNnz` 的 `rows` 轮（≈ INT64_MAX/8 ⇒ 1.15e18 轮）才判得出
    // 乘积溢出。提前判的**状态码与原路径完全相同**（`XM_BAD_PARAM`）⇒ 公共面
    // 零变更；副作用只是把「慢判」变成「快判」。
    int64_t bytes = 0;
    if (requiredBytes != nullptr) {
        int64_t outerBytes = 0;
        const XmStatus ost = xm::sparse::CheckedBytes(b->rows + 1, width, &outerBytes);
        if (!XM_SUCCEEDED(ost)) {
            return ost;   // 失败：两个出参一个字节都不写
        }
    }
    int64_t nnz = 0;
    const XmStatus nst = BandNnz(b->rows, b->cols, b->lower, b->upper, &nnz);
    if (!XM_SUCCEEDED(nst)) {
        return nst;
    }
    if (requiredBytes != nullptr) {
        const XmStatus bst = TargetBytes(b->rows + 1, nnz, width, &bytes);
        if (!XM_SUCCEEDED(bst)) {
            return bst;
        }
    }

    // ── 阶段二：写调用方出参（此后不再有失败点）────────────────────────────
    *requiredNnz = nnz;
    if (requiredBytes != nullptr) {
        *requiredBytes = bytes;
    }
    return XM_OK;
}

XmStatus XmSparse_BandToCsr(const XmSparseBand* b, XmSparseMatrix* dst, int64_t* written)
{
    if ((b == nullptr) || (dst == nullptr) || (written == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateBand(b);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    if (b->rows == INT64_MAX) {
        return XM_BAD_PARAM;      // 行指针长度 rows + 1 会溢出
    }
    // ── **判定点**：需求量（本入口在**任何写入之前**必须先确定的量）────────
    // 需求量决定 ① 容量判据（`dst->nnz < required` ⇒ `XM_OVERFLOW` + 写需求数，
    // 22 篇 §3.1 例外 E1）② 目标列索引缓冲的判据 ③ 成功时 `*written` 的值。
    // ⇒ 判定点**必须在写入之前**（此时目标与 `written` 一个字节都没写 ⇒ 可安全
    //    提前，且不留半写状态）。
    // ★ **按对角线闭式求和**（不是按行累加）：行数是自由参数 ⇒ 按行累加要跑
    //   `rows` 轮（`INT64_MAX/8` ⇒ 1.15e18 轮）⇒ 极端行数下判定点**不可达**
    //   （挂起数十分钟至数小时；26 篇 A-192）⇒ 闭式把到达代价降到 `O(diags)`
    //   （`diags` 被源结构已提交的带缓冲长度钉死）⇒ 判定点恒可达。
    // ★ **状态码与写入语义零变更**：闭式与行主序数的是同一个位置集合 ⇒ 需求数
    //   逐值相等 ⇒ 容量判据、缓冲判据、`written` 的取值**与修前逐位相同**
    //   （`XM_OVERFLOW` 仍写需求数；其余失败仍一个出参都不写）。
    int64_t required = 0;
    const XmStatus nst = BandAreaByDiagonal(b->rows, b->cols, b->lower, b->upper, &required);
    if (!XM_SUCCEEDED(nst)) {
        return nst;
    }
    // 容量判据先于形状判据（与 `XmSparse_Convert` 同款：容量不足是调用方的下一步）
    if (dst->nnz < required) {
        *written = required;       // 两段式：容量不足 ⇒ 写需求数（22 篇 §3.1）
        return XM_OVERFLOW;
    }
    const XmStatus cst = CheckCsrTarget(dst, b->rows, b->cols, required, b->data != nullptr);
    if (!XM_SUCCEEDED(cst)) {
        return cst;
    }
    const bool hasValues = (dst->values != nullptr);

    // ── 行指针（逐行累加；行内元素数 = 列区间长度）────────────────────────
    // ★ `rows` 已被 `CheckCsrTarget` 钉死（`dst->rowPtr.count >= rows + 1` ⇒
    //   行数被**目标已提交的行指针缓冲**钉死）⇒ 本循环被已提交内存钉死。
    int64_t pos = 0;
    xm::sparse::IndexSet(dst->rowPtr, 0, 0);
    for (int64_t i = 0; i < b->rows; ++i) {
        int64_t lo = 0;
        int64_t hi = 0;
        const XmStatus rst = BandRowRange(b->cols, b->lower, b->upper, i, &lo, &hi);
        if (!XM_SUCCEEDED(rst)) {
            return rst;
        }
        if (hi >= lo) {
            pos += (hi - lo + 1);
        }
        xm::sparse::IndexSet(dst->rowPtr, i + 1, pos);
    }

    // ── 列索引与值（行内列递增 ⇒ 列索引升序；R6）─────────────────────────
    int64_t k = 0;
    for (int64_t i = 0; i < b->rows; ++i) {
        int64_t lo = 0;
        int64_t hi = 0;
        const XmStatus rst = BandRowRange(b->cols, b->lower, b->upper, i, &lo, &hi);
        if (!XM_SUCCEEDED(rst)) {
            return rst;
        }
        for (int64_t j = lo; j <= hi; ++j) {
            const int64_t idx = (((i - j) + b->upper) * b->ld) + j;
            xm::sparse::IndexSet(dst->colIdx, k, j);
            if (hasValues) {
                dst->values[k] = b->data[idx];
            }
            ++k;
        }
    }
    dst->nnz    = required;
    dst->sorted = 1;
    *written    = required;
    return XM_OK;
}

XmStatus XmSparse_BsrToCsrAsk(const XmSparseBsr* b, XmIndexType type, int64_t* requiredNnz,
                               int64_t* requiredBytes)
{
    if ((b == nullptr) || (requiredNnz == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((type != XM_INDEX_I32) && (type != XM_INDEX_I64)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateBsr(b);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    if (b->logicalRows == INT64_MAX) {
        return XM_BAD_PARAM;      // 行指针长度 logicalRows + 1 会溢出
    }
    const int64_t width = xm::sparse::IndexWidth(type);

    // ── 阶段一：完成**全部可能失败**的计算（此时两个出参一个字节都没写）────
    // 公共头写明「`requiredNnz` 失败时不写」（22 篇 §3.1）⇒ ⇒ 出参必须排在
    // **最后一个失败点之后**。（原实现先把 `*requiredNnz` 写掉、再做可能失败的
    // `TargetBytes` ⇒ 乘积溢出判 `XM_BAD_PARAM` 时失败路径已改写出参。）
    //
    // 行指针的字节数只依赖 `logicalRows` 与索引宽度 ⇒ 提前判定（同带状段：把
    // "先跑完 `BsrNnz` 再判溢出"变成"先判溢出"）⇒ 状态码不变，公共面零变更。
    int64_t bytes = 0;
    if (requiredBytes != nullptr) {
        int64_t outerBytes = 0;
        const XmStatus ost = xm::sparse::CheckedBytes(b->logicalRows + 1, width, &outerBytes);
        if (!XM_SUCCEEDED(ost)) {
            return ost;   // 失败：两个出参一个字节都不写
        }
    }
    int64_t nnz = 0;
    const XmStatus nst = BsrNnz(*b, &nnz);
    if (!XM_SUCCEEDED(nst)) {
        return nst;
    }
    if (requiredBytes != nullptr) {
        const XmStatus bst = TargetBytes(b->logicalRows + 1, nnz, width, &bytes);
        if (!XM_SUCCEEDED(bst)) {
            return bst;
        }
    }

    // ── 阶段二：写调用方出参（此后不再有失败点）────────────────────────────
    *requiredNnz = nnz;
    if (requiredBytes != nullptr) {
        *requiredBytes = bytes;
    }
    return XM_OK;
}

XmStatus XmSparse_BsrToCsr(const XmSparseBsr* b, XmSparseMatrix* dst, int64_t* written)
{
    if ((b == nullptr) || (dst == nullptr) || (written == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateBsr(b);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    if (b->logicalRows == INT64_MAX) {
        return XM_BAD_PARAM;      // 行指针长度 logicalRows + 1 会溢出
    }
    // ── **判定点**（同带状段）：需求量在任何写入之前确定 ───────────────────
    // ★ **块稀疏侧不需要闭式**（与带状的**根本差别**）：`XmSparse_ValidateBsr`
    //   要求 `rowPtr.count == ceil(logicalRows / blockRows) + 1` ⇒ **块行数被源
    //   结构的已提交缓冲长度钉死** ⇒ `BsrNnz` 的外层轮数 ≤ `rowPtr.count`、内层
    //   轮数 = 已存块数 ≤ `colIdx.count` ⇒ 工作量被**已提交内存**钉死 ⇒ 逻辑
    //   行数这一维度**不可**触发 A-192 的挂起（带状的 `rows` 才是自由参数）。
    //   ⇒ 本段代码路径**未改**（阴性结论：查过了，确认干净）。
    int64_t required = 0;
    const XmStatus nst = BsrNnz(*b, &required);
    if (!XM_SUCCEEDED(nst)) {
        return nst;
    }
    // 容量判据先于形状判据（与 `XmSparse_Convert` 同款）
    if (dst->nnz < required) {
        *written = required;       // 两段式：容量不足 ⇒ 写需求数（22 篇 §3.1）
        return XM_OVERFLOW;
    }
    const XmStatus cst =
        CheckCsrTarget(dst, b->logicalRows, b->logicalCols, required, b->blockValues != nullptr);
    if (!XM_SUCCEEDED(cst)) {
        return cst;
    }
    const bool hasValues = (dst->values != nullptr);

    int64_t perBlock = 0;
    const XmStatus mst = CheckedMul(b->blockRows, b->blockCols, &perBlock);
    if (!XM_SUCCEEDED(mst)) {
        return mst;
    }
    const int64_t blockRowCount = CeilDiv(b->logicalRows, b->blockRows);

    // ── 行指针（块行内每行的元素数相同 ⇒ 逐行累加）────────────────────────
    int64_t pos = 0;
    int64_t row = 0;
    xm::sparse::IndexSet(dst->rowPtr, 0, 0);
    for (int64_t br = 0; br < blockRowCount; ++br) {
        const int64_t rcount = BsrBlockRows(*b, br);
        const int64_t beg    = xm::sparse::IndexGet(b->rowPtr, br);
        const int64_t end    = xm::sparse::IndexGet(b->rowPtr, br + 1);
        int64_t perRow = 0;
        for (int64_t k = beg; k < end; ++k) {
            const int64_t bc     = xm::sparse::IndexGet(b->colIdx, k);
            const int64_t ccount = BsrBlockCols(*b, bc);
            const XmStatus ast   = CheckedAdd(perRow, ccount, &perRow);
            if (!XM_SUCCEEDED(ast)) {
                return ast;
            }
        }
        for (int64_t li = 0; li < rcount; ++li) {
            const XmStatus ast = CheckedAdd(pos, perRow, &pos);
            if (!XM_SUCCEEDED(ast)) {
                return ast;
            }
            ++row;
            xm::sparse::IndexSet(dst->rowPtr, row, pos);
        }
    }

    // ── 列索引与值（块行内块列升序 ⇒ 目标行内列升序；R6）──────────────────
    int64_t k = 0;
    row = 0;
    for (int64_t br = 0; br < blockRowCount; ++br) {
        const int64_t rcount = BsrBlockRows(*b, br);
        const int64_t beg    = xm::sparse::IndexGet(b->rowPtr, br);
        const int64_t end    = xm::sparse::IndexGet(b->rowPtr, br + 1);
        for (int64_t li = 0; li < rcount; ++li) {
            ++row;
            for (int64_t kk = beg; kk < end; ++kk) {
                const int64_t bc     = xm::sparse::IndexGet(b->colIdx, kk);
                const int64_t ccount = BsrBlockCols(*b, bc);
                const int64_t base   = kk * perBlock;   // 块起始偏移
                for (int64_t lj = 0; lj < ccount; ++lj) {
                    xm::sparse::IndexSet(dst->colIdx, k, (bc * b->blockCols) + lj);
                    if (hasValues) {
                        dst->values[k] = b->blockValues[base + (li * b->blockCols) + lj];
                    }
                    ++k;
                }
            }
        }
    }
    dst->nnz    = required;
    dst->sorted = 1;
    *written    = required;
    return XM_OK;
}
