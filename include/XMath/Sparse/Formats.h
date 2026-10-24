/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Formats.h
 *  模块:   sparse（L4 稀疏与图） / formats（稀疏格式与索引契约）
 *  职责:   CSR / CSC / COO / 带状 / 块稀疏的内存布局契约、索引宽度判据与格式互转
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 索引宽度是"内容属性"不是"类型属性"**：公共 ABI 用 `void* + indexType`
 *      承载宽度（08 篇 §2.1）—— 布局必须冻结（00 篇 §6.1）而宽度可变；若把宽度
 *      写进类型（`int32_t*` / `int64_t*` 二选一），小矩阵就得整份复制一套 API
 *      才能省内存，那不是省内存而是复制一套契约。
 *
 *      **R2 溢出判据是契约不是建议**：08 篇 §2.1 的四条判据（行指针长度 / 列数 /
 *      非零元数 / 留一格）任何一条不满足就必须用 I64。理由是索引溢出**静默破坏
 *      结果**（越界写进相邻内存，库内测试仍可能全绿）⇒ 判据落在入口
 *      （`XmSparse_IndexTypeFor` / `XmSparse_ValidateMatrix`），不靠调用方自觉。
 *
 *      **R3 转换是纯函数、失败不半写**：源矩阵只读；目标矩阵在成功前保持调用方
 *      原值（08 篇 §5「事务性」）⇒ 容量不足时返回 `XM_OVERFLOW` 并在需求数出参
 *      写需求（22 篇 §3.1），其余失败一律不写任何出参。
 *
 *      **R4 本层不做任何默认重排**（08 篇 §4.4 前提 2）：转换路径**不改变编号**
 *      —— 转换前后的非零元位置逐位相同。库里若偷偷重排，调用方就无法固定输入，
 *      位级可复现承诺（03 篇 §6）随之失效。
 *
 *      **R5 带状 / 块稀疏用**独立结构**，不是 `XmSparseMatrix` 的新 kind**：08 篇
 *      §2.2 明写"二者的索引语义与 CSR 不同"（带状是**对角线寻址**、块稀疏是**块级
 *      rowPtr + colIdx + 稠密块**）⇒ 塞进 `XmSparseMatrix` 会让 `rowPtr` / `colIdx`
 *      两个字段在不同 kind 下含义不同 ⇒ **纯新增公共类型 ⇒ 既有结构零 ABI 破坏**；
 *      `XM_SPARSE_BAND` / `XM_SPARSE_BSR` 两个枚举值**只增不改**，且在
 *      `XmSparseMatrix` 中**仍不支持**（请求返回 `XM_UNSUPPORTED`）。
 *
 *      **R6 带状的 `ld` 由库计算，不接受调用方给定**：元素寻址公式是
 *      `data[(i - j + upper) * ld + j]`，其中列下标 `j` 最大到 `cols - 1` ⇒ 仅
 *      `ld >= lower + upper + 1` **不足以**保证不越界（也不与下一条对角线重叠）
 *      ⇒ 契约收紧为 `ld >= max(cols, lower + upper + 1)`（08 篇 §2.2 订正）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status
 *  导出:   XmIndexType、XmIndexArray、XmSparseKind、XmSparseMatrix、XmSparseCoo、
 *          XmSparseBand、XmSparseBsr、XmSparse_IndexTypeFor、XmSparse_IndexArrayAlloc、
 *          XmSparse_IndexArrayFree、XmSparse_ConvertIndex、XmSparse_MatrixAlloc、
 *          XmSparse_MatrixAllocValues、XmSparse_MatrixFree、XmSparse_ValidateMatrix、
 *          XmSparse_ConvertAsk、XmSparse_Convert、XmSparse_CooAlloc、XmSparse_CooFree、
 *          XmSparse_CooAllocValues、XmSparse_AssembleAsk、XmSparse_Assemble、
 *          XmSparse_CsrToCoo、XmSparse_BandAlloc、XmSparse_BandFree、XmSparse_BandGet、
 *          XmSparse_BandSet、XmSparse_ValidateBand、XmSparse_BsrAlloc、XmSparse_BsrFree、
 *          XmSparse_BsrGet、XmSparse_BsrSet、XmSparse_ValidateBsr、
 *          XmSparse_BandToCsrAsk、XmSparse_BandToCsr、XmSparse_BsrToCsrAsk、XmSparse_BsrToCsr
 *  不变量: ① 转换路径不改变编号（非零元位置逐位不变）；② 失败路径不写任何出参；
 *          ③ `XM_OVERFLOW` 路径必写需求数；④ I32 判据留一格（各项 ≤ INT32_MAX−1）；
 *          ⑤ 目标矩阵在成功前保持调用方原值（事务性）；
 *          ⑥ 带状 `ld >= max(cols, lower + upper + 1)`；⑦ 块稀疏块行内列索引严格升序；
 *          ⑧ 带状 / 块稀疏转 CSR 是**位精确搬运**（误差恒为 0 ⇒ 逐元素位模式相等）
 *  线程:   immutable（纯函数；缓冲区由调用方提供）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— 存储契约）
 *      2026-10-23  rev2  W28（公共承诺无背书）：撤回 `XmSparse_ConvertIndex` 的
 *                             `@retval XM_OOM` —— 本转换**零分配**（目标索引缓冲由
 *                             调用方按 `src->count` **预分配**，见 `@param dst`）⇒
 *                             实现里**不存在**该失败路径 ⇒ 公共面不承诺该码
 *                             （**只改注释 ⇒ ABI 零漂移**）；并补 `@note` 写明
 *                             「零分配 ⇒ 无 `XM_OOM` 路径」
 *      2026-10-23  rev3  W-D（R7 波次 L4 路权）：新增**带状**（`XmSparseBand`）与
 *                             **块稀疏**（`XmSparseBsr`）两个独立结构与 10 个入口
 *                             （读 / 写 / 校验 / 分配 / 释放）。**既有结构零字段改动
 *                             ⇒ ABI 零漂移**；`XM_SPARSE_BAND` / `XM_SPARSE_BSR` 的
 *                             枚举值**未动**（只增不改），仅把「本批未实现」的措辞
 *                             改为如实措辞（有独立结构 ⇒ 在 `XmSparseMatrix` 中
 *                             仍返回 `XM_UNSUPPORTED`）
 *      2026-10-24  rev4  L4 第三波：新增**带状 / 块稀疏 → CSR 的格式转换**四个入口
 *                             （`_BandToCsrAsk` / `_BandToCsr` / `_BsrToCsrAsk` /
 *                             `_BsrToCsr`）。**既有声明与既有结构零字段改动**
 *                             ⇒ 只增不改；`XM_SPARSE_BAND` / `XM_SPARSE_BSR` 在
 *                             `XmSparseMatrix` 中**仍**返回 `XM_UNSUPPORTED`
 *                             （本波只提供**独立结构 → CSR** 的转换入口）
 *============================================================================*/
#ifndef XMATH_SPARSE_FORMATS_H
#define XMATH_SPARSE_FORMATS_H

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 索引元素类型（属 ABI；枚举值只增不改）
typedef enum XmIndexType {
    XM_INDEX_I32 = 0, ///< 32 位有符号索引（小矩阵省一半索引内存）
    XM_INDEX_I64 = 1  ///< 64 位有符号索引（本库默认；大矩阵唯一安全选择）
} XmIndexType;

/// 稀疏格式种类（属 ABI；枚举值只增不改）
typedef enum XmSparseKind {
    XM_SPARSE_CSR = 0, ///< 压缩行存储（通用主力：按行访问）
    XM_SPARSE_CSC = 1, ///< 压缩列存储（按列访问：列主元 / 列切片）
    XM_SPARSE_COO = 2, ///< 坐标格式（装配中间态：允许重复项）
    XM_SPARSE_BAND = 3, ///< 带状存储（**有独立结构** `XmSparseBand` ⇒ 本枚举值在
                       ///< `XmSparseMatrix` 中**仍不支持**：请求返回 `XM_UNSUPPORTED`）
    XM_SPARSE_BSR = 4  ///< 块稀疏存储（**有独立结构** `XmSparseBsr` ⇒ 本枚举值在
                      ///< `XmSparseMatrix` 中**仍不支持**：请求返回 `XM_UNSUPPORTED`）
} XmSparseKind;

/// 索引数组（宽度可变的索引容器）
/// @note `data` 的元素类型由 `indexType` 解释；`count == 0` 时 `data` 可为 NULL。
typedef struct XmIndexArray {
    void*       data;        ///< 索引数据基址；元素类型由 indexType 决定；count 为 0 时可为 NULL
    XmIndexType indexType;   ///< data 的元素类型解释；data 非 NULL 时必须有效
    int64_t     count;       ///< 元素个数；>= 0
    uint8_t     owned;       ///< 1 = 本结构拥有 data（由本层释放）；0 = 调用方拥有
    uint8_t     reserved[7]; ///< 保留；必须置 0
} XmIndexArray;

/// 稀疏矩阵（CSR / CSC 承载；COO 用独立的 XmSparseCoo）
typedef struct XmSparseMatrix {
    uint32_t     structSize;  ///< 调用方必须填 sizeof(XmSparseMatrix)
    XmSparseKind kind;        ///< 格式种类；本批支持 CSR 与 CSC
    int64_t      rows;        ///< 行数；>= 0
    int64_t      cols;        ///< 列数；>= 0
    int64_t      nnz;         ///< 非零元个数；>= 0（**分配后为容量**，转换成功后为实数）
    XmIndexArray rowPtr;      ///< CSR：行指针（长度 rows+1）；CSC：列指针（长度 cols+1）
    XmIndexArray colIdx;      ///< CSR：列索引（长度 nnz）；CSC：行索引（长度 nnz）
    double*      values;      ///< 非零元值；可为 NULL ⇒ 仅结构（pattern-only）
    uint8_t      sorted;      ///< 1 = 被索引方向的索引严格升序
    uint8_t      valuesOwned; ///< 1 = 本结构拥有 values
    uint8_t      reserved[6]; ///< 保留；必须置 0
} XmSparseMatrix;

/// 坐标格式（三通装配的输入态：允许重复项与未排序）
typedef struct XmSparseCoo {
    uint32_t     structSize;  ///< 调用方必须填 sizeof(XmSparseCoo)
    int64_t      nnz;         ///< 条目个数；>= 0
    XmIndexArray rowIdx;      ///< 行索引；长度 nnz
    XmIndexArray colIdx;      ///< 列索引；长度 nnz
    double*      values;      ///< 值；可为 NULL ⇒ **仅结构**（与 XmSparseMatrix 同款语义）
    uint8_t      valuesOwned; ///< 1 = 本层拥有 values
    uint8_t      reserved[7]; ///< 保留；必须置 0
} XmSparseCoo;

/// 带状存储（**独立结构**：对角线寻址，索引语义与 CSR 不同 ⇒ 不复用 XmSparseMatrix）
/// @note 带内条件：`-(upper) <= i - j <= lower`（`lower` 条下带半宽、`upper` 条上带半宽）。
/// @note 元素 `(i,j)` 的地址是 `data[(i - j + upper) * ld + j]`（08 篇 §2.2）。
typedef struct XmSparseBand {
    uint32_t structSize;  ///< 调用方必须填 sizeof(XmSparseBand)
    int64_t  rows;        ///< 行数；>= 0
    int64_t  cols;        ///< 列数；>= 0
    int64_t  lower;       ///< 下带半宽；>= 0
    int64_t  upper;       ///< 上带半宽；>= 0
    int64_t  ld;          ///< 行跨度（leading dimension）；>= max(cols, lower + upper + 1)
                          ///<（**输出**：由 `XmSparse_BandAlloc` 计算并回填；元素寻址公式
                          ///< 的列下标最大到 `cols - 1` ⇒ 仅 `lower + upper + 1` 不足以
                          ///< 保证不越界、不与下一条对角线重叠）
    double*  data;        ///< 带状存储；元素 (i,j) 位于 data[(i - j + upper) * ld + j]
    uint8_t  dataOwned;   ///< 1 = 本层拥有 data
    uint8_t  reserved[7]; ///< 保留；必须置 0
} XmSparseBand;

/// 块稀疏存储（**独立结构**：块级 rowPtr + colIdx + 稠密块 ⇒ 不复用 XmSparseMatrix）
/// @note 块行数 = `ceil(logicalRows / blockRows)`；块列数 = `ceil(logicalCols / blockCols)`。
/// @note 块内 `(li,lj)` 的偏移是 `li * blockCols + lj`（**块内行主序**，矩形块亦成立）。
typedef struct XmSparseBsr {
    uint32_t     structSize;      ///< 调用方必须填 sizeof(XmSparseBsr)
    int64_t      blockRows;       ///< 块行高；> 0
    int64_t      blockCols;       ///< 块列宽；> 0
    int64_t      logicalRows;     ///< 逻辑行数；>= 0
    int64_t      logicalCols;     ///< 逻辑列数；>= 0
    int64_t      nnzBlocks;       ///< 非零块个数；>= 0（分配后为**容量**）
    XmIndexArray rowPtr;          ///< 块行指针；长度 = 块行数 + 1
    XmIndexArray colIdx;          ///< 块列索引；**已用段长度** = nnzBlocks（数组本身是
                                  ///< 容量缓冲，可长于已用段）；块行内**严格升序**
    double*      blockValues;     ///< 块数据；长度 nnzBlocks * blockRows * blockCols
                                  ///<（尾部残块按**完整**块尺寸分配，超出逻辑矩阵的
                                  ///< 部分恒 0，是**填充**、不构成矩阵元素）
    uint8_t      blockValuesOwned;///< 1 = 本层拥有 blockValues
    uint8_t      reserved[7];     ///< 保留；必须置 0
} XmSparseBsr;

/**
 * @brief 按 08 篇 §2.1 的四条判据给出**建议索引宽度**。[STABLE]
 * @param[in]  rows  行数；须 >= 0。
 * @param[in]  cols  列数；须 >= 0。
 * @param[in]  nnz   非零元数；须 >= 0。
 * @param[out] out   建议的索引宽度（I32 或 I64）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空，或任一维度为负。
 * @note 判据（**留一格**）：`rows+1`（行指针长度）、`cols`、`nnz` 三项**均**
 *       ≤ `INT32_MAX − 1` 时用 I32，否则用 I64。留一格是防 `ptr[i+1] + 1`
 *       类 off-by-one 溢出（08 篇 §2.1 的工程选择）。
 * @note 本函数**只判不拒**：I64 永远合法 ⇒ 任何合法维度都能得到答案；
 *       "I32 结构里出现越界值"由 `XmSparse_ValidateMatrix` 判为 XM_BAD_PARAM。
 * @see XmSparse_ValidateMatrix()
 */
XmStatus XmSparse_IndexTypeFor(int64_t rows, int64_t cols, int64_t nnz, XmIndexType* out);

/**
 * @brief 分配索引数组（元素清零）。[STABLE]
 * @param[out] out   待填充的索引数组（失败时不写）。
 * @param[in]  count 元素个数；须 >= 0。
 * @param[in]  type  元素类型（I32 或 I64）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空，或 count 为负。
 * @retval XM_OOM       分配失败。
 * @note 分配成功后 `owned = 1`（本层负责释放，见 `XmSparse_IndexArrayFree`）。
 * @note `count == 0` 时成功且 `data == NULL`（与 Core 的 `XmMem_Alloc` 同款语义）。
 * @see XmSparse_IndexArrayFree()
 */
XmStatus XmSparse_IndexArrayAlloc(XmIndexArray* out, int64_t count, XmIndexType type);

/**
 * @brief 释放索引数组（仅当 `owned == 1` 时释放 `data`）。[STABLE]
 * @param[in,out] arr 目标索引数组；可为 NULL（无操作）。
 * @note 释放后该结构的 `data` 置 NULL、`count` 置 0、`owned` 置 0。
 * @note `owned == 0`（调用方拥有）时**不释放** `data`，只清零标记。
 * @see XmSparse_IndexArrayAlloc()
 */
void XmSparse_IndexArrayFree(XmIndexArray* arr);

/**
 * @brief 索引数组的宽度转换（I32 ⇄ I64）。[STABLE]
 * @param[in]  src    源索引数组（只读）。
 * @param[out] dst    目标索引数组（须由调用方按 `src->count` 预分配）。
 * @param[in]  target 目标宽度。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src/dst 为空，或 dst 的容量 < src 的元素个数。
 * @note **I64 → I32 必须重检溢出**：任一元素 > `INT32_MAX − 1` ⇒ XM_BAD_PARAM
 *       （08 篇 §2.1「转换方向安全性」）—— 这是**数据非法**，不是数值失效。
 * @note **目标数组不被部分写入**：溢出检查在转换**之前**完成 ⇒ 失败时 dst 保持
 *       调用方原值（08 篇 §6 锚点 1）。
 * @note **本转换零分配**：目标索引缓冲由调用方按 `src->count` **预分配**（见
 *       `@param dst`）⇒ 函数体内**没有任何分配动作** ⇒ **不存在 `XM_OOM` 失败
 *       路径**（公共面因此**不承诺**该码）；在册断言以「注入任何分配都失败的
 *       分配器」把这条钉住（零分配 ⇒ 仍 `XM_OK`）。
 * @see XmSparse_IndexTypeFor()
 */
XmStatus XmSparse_ConvertIndex(const XmIndexArray* src, XmIndexArray* dst, XmIndexType target);

/**
 * @brief 分配稀疏矩阵的**索引**缓冲（**容量语义**；值数组另行分配）。[STABLE]
 * @param[out] out         待填充的矩阵（失败时不写）。
 * @param[in]  kind        格式种类；本批支持 CSR 与 CSC。
 * @param[in]  rows        行数；须 >= 0。
 * @param[in]  cols        列数；须 >= 0。
 * @param[in]  capacityNnz 非零元**容量**；须 >= 0。
 * @param[in]  type        索引宽度。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空、维度为负，或 kind 为 XM_SPARSE_COO
 *                    （COO 用 `XmSparse_CooAlloc`）。
 * @retval XM_UNSUPPORTED kind 为 XM_SPARSE_BAND / XM_SPARSE_BSR（**有独立结构**
 *                    `XmSparseBand` / `XmSparseBsr` ⇒ 本枚举值在 `XmSparseMatrix`
 *                    中**仍不支持**）。
 * @retval XM_OOM       分配失败。
 * @note 成功后 `out->nnz == capacityNnz`（**是容量，不是实数**）—— 调用方
 *       填充内容后再自行改写；转换入口以入口处的 `nnz` 作为容量判据。
 * @note 本函数**只分配索引**：`values` 保持 NULL（**仅结构**）。需要数值时再调
 *       `XmSparse_MatrixAllocValues` —— 拆成两步是因为"仅结构"与"带值"是两种
 *       **语义状态**，而转换要求源与目标的状态一致（否则目标的"有值/无值"含义
 *       会在转换中悄悄漂移）。
 * @see XmSparse_MatrixAllocValues()
 */
XmStatus XmSparse_MatrixAlloc(XmSparseMatrix* out, XmSparseKind kind, int64_t rows, int64_t cols,
                               int64_t capacityNnz, XmIndexType type);

/**
 * @brief 为已分配的稀疏矩阵追加**值数组**（由仅结构变为带值）。[STABLE]
 * @param[in,out] m           目标矩阵（须已由 `XmSparse_MatrixAlloc` 分配）。
 * @param[in]    capacityNnz  值数组容量；须 >= 0 且不小于 `m->nnz`。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM m 为空、容量为负或不小于 m->nnz。
 * @retval XM_OOM       分配失败。
 * @note 成功后 `m->values != NULL` 且 `m->valuesOwned == 1`（本层负责释放）。
 * @note 重复调用是**幂等**的：已有值数组时直接返回 XM_OK，不重复分配。
 * @see XmSparse_MatrixAlloc()
 */
XmStatus XmSparse_MatrixAllocValues(XmSparseMatrix* m, int64_t capacityNnz);

/**
 * @brief 释放稀疏矩阵持有的缓冲并清零结构。[STABLE]
 * @param[in,out] m 目标矩阵；可为 NULL（无操作）。
 * @note 只释放 `owned == 1` 的缓冲（索引数组与 values）。
 * @see XmSparse_MatrixAlloc()
 */
void XmSparse_MatrixFree(XmSparseMatrix* m);

/**
 * @brief 校验稀疏矩阵的结构合法性。[STABLE]
 * @param[in] m 待校验矩阵（只读）。
 * @return XmStatus 合法返回 XM_OK。
 * @retval XM_BAD_PARAM 结构非法：`structSize` 不匹配、维度为负、行指针长度不符、
 *                    行指针非单调或首尾越界、索引越界、I32 结构里出现 > INT32_MAX−1
 *                    的索引、值含 NaN。
 * @retval XM_UNSUPPORTED kind 为 XM_SPARSE_COO / XM_SPARSE_BAND / XM_SPARSE_BSR
 *                    （后两者**有独立结构** ⇒ 在 `XmSparseMatrix` 中**仍不支持**）。
 * @note 值含 **±Inf** 不判错（允许的极限值）；**NaN 判坏参数**（03 篇 §5.1：
 *       NaN 不携带信息，判成数值失效会让调用方分不清"数据脏"与"算法不稳"）。
 * @note 行指针长度：CSR 须为 `rows+1`，CSC 须为 `cols+1`（08 篇 §2.2）。
 * @see XmSparse_IndexTypeFor()
 */
XmStatus XmSparse_ValidateMatrix(const XmSparseMatrix* m);

/**
 * @brief 格式转换的**两段式第一段**：查询目标格式的需求量。[STABLE]
 * @param[in]  src           源矩阵（只读；须通过 `XmSparse_ValidateMatrix`）。
 * @param[in]  target        目标格式（CSR / CSC / COO）。
 * @param[out] requiredNnz   需求的非零元个数（失败时不写）。
 * @param[out] requiredBytes 需求的索引 + 值字节数（可为 NULL；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src 为空 / 非法，或 requiredNnz 为空。
 * @retval XM_UNSUPPORTED 源或目标格式在 `XmSparseMatrix` 中**不支持**（带状 / 块稀疏
 *                    **有独立结构** `XmSparseBand` / `XmSparseBsr` ⇒ 本版**不做**
 *                    格式转换）。
 * @note CSR ⇄ CSC ⇄ COO 的非零元个数**守恒**（转换不增不减元）⇒
 *       `requiredNnz == src->nnz`；本函数仍按查询语义给出，便于调用方统一处理。
 * @note `requiredBytes` 只计**目标侧**的索引与值缓冲（不含源）。
 * @see XmSparse_Convert()
 */
XmStatus XmSparse_ConvertAsk(const XmSparseMatrix* src, XmSparseKind target, int64_t* requiredNnz,
                              int64_t* requiredBytes);

/**
 * @brief 格式转换的**两段式第二段**：CSR ⇄ CSC。[STABLE]
 * @param[in]  src    源矩阵（只读）。
 * @param[out] dst    目标矩阵（须由调用方按 `XmSparse_ConvertAsk` 的需求预分配）。
 * @param[out] written 实际写入的非零元个数（成功时写；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src/dst 为空、src 非法、dst 格式与 src 相同、维度不匹配，
 *                    或**源与目标的"有值 / 仅结构"状态不一致**。
 * @retval XM_OVERFLOW dst 的容量 < 需求数 ⇒ **在 `written` 写需求数**，dst 不被写入。
 * @retval XM_UNSUPPORTED 格式在 `XmSparseMatrix` 中**不支持**（带状 / 块稀疏**有独立
 *                    结构** ⇒ 本版**不做**格式转换）。
 * @retval XM_OOM       内存不足：竞技场（arena）分配失败。
 * @note **失败不写出参**（22 篇 §3.1）：除 `XM_OVERFLOW` 写需求数外，其余失败
 *       一律不写 `written`、不改 `dst`（事务性，08 篇 §5）。
 * @note **"有值 / 仅结构"状态必须一致**：源 `values == NULL`（仅结构）时目标也
 *       必须 `values == NULL`；源带值时目标必须已由 `XmSparse_MatrixAllocValues`
 *       分配好值数组。否则转换会让目标的"有值 / 无值"含义悄悄漂移。
 * @note **转换不改变编号**：转换前后的非零元位置逐位相同（本层不做默认重排，
 *       08 篇 §4.4 前提 2）。
 * @see XmSparse_ConvertAsk()
 */
XmStatus XmSparse_Convert(const XmSparseMatrix* src, XmSparseMatrix* dst, int64_t* written);

/**
 * @brief 分配坐标格式的索引与值缓冲（**容量语义**）。[STABLE]
 * @param[out] out  待填充的 COO（失败时不写）。
 * @param[in]  nnz  条目**容量**；须 >= 0。
 * @param[in]  type 索引宽度。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空或 nnz 为负。
 * @retval XM_OOM       分配失败。
 * @see XmSparse_CooFree()
 */
XmStatus XmSparse_CooAlloc(XmSparseCoo* out, int64_t nnz, XmIndexType type);

/**
 * @brief 释放坐标格式持有的缓冲并清零结构。[STABLE]
 * @param[in,out] coo 目标 COO；可为 NULL（无操作）。
 * @see XmSparse_CooAlloc()
 */
void XmSparse_CooFree(XmSparseCoo* coo);

/**
 * @brief 为已分配的坐标格式追加**值数组**（由仅结构变为带值）。[STABLE]
 * @param[in,out] coo          目标 COO（须已由 `XmSparse_CooAlloc` 分配）。
 * @param[in]     capacityNnz  值数组容量；须 >= 0 且不小于 `coo->nnz`。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM coo 为空、容量为负或不小于 coo->nnz。
 * @retval XM_OOM       分配失败。
 * @note 成功后 `coo->values != NULL` 且 `coo->valuesOwned == 1`。
 * @note 重复调用是**幂等**的：已有值数组时直接返回 XM_OK，不重复分配。
 * @see XmSparse_CooAlloc()
 */
XmStatus XmSparse_CooAllocValues(XmSparseCoo* coo, int64_t capacityNnz);

/**
 * @brief 三通装配的**两段式第一段**：查询装配需求。[STABLE]
 * @param[in]  coo           源坐标格式（只读）。
 * @param[in]  rows          目标行数；须 >= 0。
 * @param[in]  cols          目标列数；须 >= 0。
 * @param[out] requiredNnz   需求的非零元个数（失败时不写）。
 * @param[out] requiredBytes 需求的索引 + 值字节数（可为 NULL；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM coo 为空 / 非法、维度为负，或 requiredNnz 为空。
 * @retval XM_OOM       内存不足：竞技场（arena）分配失败。
 * @note 需求 = **去重后的非零元个数**（<= `coo->nnz`）；重复项在装配时累加。
 * @see XmSparse_Assemble()
 */
XmStatus XmSparse_AssembleAsk(const XmSparseCoo* coo, int64_t rows, int64_t cols,
                               int64_t* requiredNnz, int64_t* requiredBytes);

/**
 * @brief 三通装配的**两段式第二段**：COO → CSR（重复项累加、去重、排序）。[STABLE]
 * @param[in]  coo    源坐标格式（只读）。
 * @param[in]  rows   目标行数；须 >= 0。
 * @param[in]  cols   目标列数；须 >= 0。
 * @param[out] dst    目标 CSR（须由调用方按 `XmSparse_AssembleAsk` 的需求预分配）。
 * @param[out] written 实际写入的非零元个数（成功时写；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM coo/dst 为空、coo 非法、维度为负、COO 的行列索引越界，
 *                    或**源与目标的"有值 / 仅结构"状态不一致**。
 * @retval XM_OVERFLOW dst 的容量 < 需求数 ⇒ **在 `written` 写需求数**，dst 不被写入。
 * @retval XM_OOM       分配失败。
 * @note **求和顺序固定为「行序 → 列序 → 插入序」**（08 篇 §4.3）⇒ 同一 COO
 *       装配两次结果**逐位相同**（幂等，08 篇 §6 锚点 5）。
 * @note 输出 CSR 的列索引**按行严格升序**（`sorted = 1`）。
 * @note **源与目标的"有值 / 仅结构"状态必须一致**（COO 无值 ⇒ 目标亦无值）。
 * @see XmSparse_AssembleAsk()
 */
XmStatus XmSparse_Assemble(const XmSparseCoo* coo, int64_t rows, int64_t cols, XmSparseMatrix* dst,
                            int64_t* written);

/**
 * @brief CSR → COO 的格式转换（两段式第二段）。[STABLE]
 * @param[in]  csr    源 CSR（只读；须通过 `XmSparse_ValidateMatrix`）。
 * @param[out] dst    目标 COO（须由调用方按 `XmSparse_ConvertAsk` 的需求预分配）。
 * @param[out] written 实际写入的条目个数（成功时写；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM csr/dst 为空，或 csr 非法 / 非 CSR。
 * @retval XM_OVERFLOW dst 的容量 < 需求数 ⇒ **在 `written` 写需求数**，dst 不被写入。
 * @retval XM_UNSUPPORTED csr 的格式本批未实现。
 * @note 输出保持**行优先序**（与 CSR 的遍历顺序一致）⇒ 转换是 O(nnz) 且无重排。
 * @see XmSparse_ConvertAsk()
 */
XmStatus XmSparse_CsrToCoo(const XmSparseMatrix* csr, XmSparseCoo* dst, int64_t* written);

/**
 * @brief 分配带状矩阵的稠密带缓冲（**行跨度由库计算**）。[STABLE]
 * @param[out] out   待填充的带状结构（失败时不写）。
 * @param[in]  rows  行数；须 >= 0。
 * @param[in]  cols  列数；须 >= 0。
 * @param[in]  lower 下带半宽；须 >= 0。
 * @param[in]  upper 上带半宽；须 >= 0。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空，或任一维度 / 带宽为负。
 * @retval XM_OOM       分配失败。
 * @note 成功后 `out->ld == max(cols, lower + upper + 1)`（**输出**）：元素寻址公式
 *       `data[(i - j + upper) * ld + j]` 的列下标最大到 `cols - 1` ⇒ 仅
 *       `lower + upper + 1` 不足以保证不越界（08 篇 §2.2 订正）。
 * @note 带缓冲**整块清零** ⇒ 带外元素读出恒为 0（结构性零）。
 * @see XmSparse_BandFree()
 */
XmStatus XmSparse_BandAlloc(XmSparseBand* out, int64_t rows, int64_t cols, int64_t lower,
                            int64_t upper);

/**
 * @brief 释放带状矩阵持有的缓冲并清零结构。[STABLE]
 * @param[in,out] b 目标带状结构；可为 NULL（无操作）。
 * @note 只释放 `dataOwned == 1` 的 `data`；释放后 `data` 置 NULL、`dataOwned` 置 0。
 * @note **幂等**：重复释放安全（第二次是空操作）。
 * @see XmSparse_BandAlloc()
 */
void XmSparse_BandFree(XmSparseBand* b);

/**
 * @brief 读取带状矩阵的一个元素。[STABLE]
 * @param[in]  b   带状结构（只读）。
 * @param[in]  i   行下标；须落在 [0, rows)。
 * @param[in]  j   列下标；须落在 [0, cols)。
 * @param[out] out 元素值（**带外元素写 0.0**；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM b / out 为空，索引越界，或结构非法。
 * @note **带外元素是结构性零**：读出 0.0 且返回 XM_OK（结构里没有这个元 ⇒ 值就是 0）。
 * @note **索引越界不写 `out`**（22 篇 §3.1）：越界是**调用方**的错，不是"值为 0"。
 * @see XmSparse_BandSet()
 */
XmStatus XmSparse_BandGet(const XmSparseBand* b, int64_t i, int64_t j, double* out);

/**
 * @brief 写入带状矩阵的一个元素。[STABLE]
 * @param[in,out] b     带状结构。
 * @param[in]     i     行下标；须落在 [0, rows)。
 * @param[in]     j     列下标；须落在 [0, cols)。
 * @param[in]     value 待写入的值；**不得为 NaN**（±Inf 允许）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM b 为空、索引越界、元素在带外，或 value 为 NaN。
 * @note **带外元素无处可写 ⇒ 报 XM_BAD_PARAM**（禁止静默丢弃：值会不声不响地丢失）。
 * @note **NaN 判坏参数**（03 篇 §5.1）；**±Inf 允许**（允许的极限值）。
 * @see XmSparse_BandGet()
 */
XmStatus XmSparse_BandSet(XmSparseBand* b, int64_t i, int64_t j, double value);

/**
 * @brief 校验带状矩阵的结构合法性。[STABLE]
 * @param[in] b 待校验的带状结构（只读）。
 * @return XmStatus 合法返回 XM_OK。
 * @retval XM_BAD_PARAM 结构非法：`structSize` 不匹配、维度 / 带宽为负、`ld` 不足、
 *                    `data` 与缓冲长度不匹配，或带内数据含 NaN。
 * @note **±Inf 不判错**（允许的极限值）；**NaN 判坏参数**（03 篇 §5.1）。
 * @note 缓冲长度 = `(rows > 0 && cols > 0) ? (lower + upper + 1) * ld : 0`。
 * @see XmSparse_BandAlloc()
 */
XmStatus XmSparse_ValidateBand(const XmSparseBand* b);

/**
 * @brief 分配块稀疏矩阵的块级索引与稠密块缓冲（**容量语义**）。[STABLE]
 * @param[out] out               待填充的块稀疏结构（失败时不写）。
 * @param[in]  blockRows         块行高；须 > 0。
 * @param[in]  blockCols         块列宽；须 > 0。
 * @param[in]  logicalRows       逻辑行数；须 >= 0。
 * @param[in]  logicalCols       逻辑列数；须 >= 0。
 * @param[in]  capacityNnzBlocks 非零块**容量**；须 >= 0。
 * @param[in]  type              索引宽度（I32 或 I64）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空、块尺寸非正、维度 / 容量为负，或索引宽度非法。
 * @retval XM_OOM       分配失败。
 * @note 成功后 `out->nnzBlocks == capacityNnzBlocks`（**是容量，不是实数**）——
 *       调用方填好 `rowPtr` / `colIdx` 后再自行改写为实际块数。
 * @note `rowPtr` 长度 = 块行数 + 1（块行数 = `ceil(logicalRows / blockRows)`）；
 *       `colIdx` 长度 = 容量；`blockValues` 长度 = 容量 * blockRows * blockCols。
 * @note **块数据整块清零** ⇒ 尾部残块的填充部分恒 0（**填充**、不构成矩阵元素）。
 * @see XmSparse_BsrFree()
 */
XmStatus XmSparse_BsrAlloc(XmSparseBsr* out, int64_t blockRows, int64_t blockCols,
                           int64_t logicalRows, int64_t logicalCols, int64_t capacityNnzBlocks,
                           XmIndexType type);

/**
 * @brief 释放块稀疏矩阵持有的缓冲并清零结构。[STABLE]
 * @param[in,out] b 目标块稀疏结构；可为 NULL（无操作）。
 * @note 释放 `rowPtr` / `colIdx`（经 `XmSparse_IndexArrayFree`）与
 *       `blockValuesOwned == 1` 的 `blockValues`。
 * @note **幂等**：重复释放安全（第二次是空操作）。
 * @see XmSparse_BsrAlloc()
 */
void XmSparse_BsrFree(XmSparseBsr* b);

/**
 * @brief 读取块稀疏矩阵的一个元素。[STABLE]
 * @param[in]  b   块稀疏结构（只读）。
 * @param[in]  i   逻辑行下标；须落在 [0, logicalRows)。
 * @param[in]  j   逻辑列下标；须落在 [0, logicalCols)。
 * @param[out] out 元素值（**所属块不存在时写 0.0**；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM b / out 为空，索引越界，或结构非法。
 * @note **块不存在是结构性零**：读出 0.0 且返回 XM_OK（结构里没有这个块 ⇒ 值就是 0）。
 * @note 块内寻址：块 `(i / blockRows, j / blockCols)` 的局部坐标
 *       `(i % blockRows, j % blockCols)`，块内偏移 = `li * blockCols + lj`。
 * @note **索引越界不写 `out`**（22 篇 §3.1）。
 * @see XmSparse_BsrSet()
 */
XmStatus XmSparse_BsrGet(const XmSparseBsr* b, int64_t i, int64_t j, double* out);

/**
 * @brief 写入块稀疏矩阵的一个元素。[STABLE]
 * @param[in,out] b     块稀疏结构。
 * @param[in]     i     逻辑行下标；须落在 [0, logicalRows)。
 * @param[in]     j     逻辑列下标；须落在 [0, logicalCols)。
 * @param[in]     value 待写入的值；**不得为 NaN**（±Inf 允许）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM b 为空、索引越界、所属块不存在，或 value 为 NaN。
 * @note **块不存在 ⇒ 无处可写 ⇒ 报 XM_BAD_PARAM**（禁止静默丢弃）。
 * @note **NaN 判坏参数**（03 篇 §5.1）；**±Inf 允许**（允许的极限值）。
 * @see XmSparse_BsrGet()
 */
XmStatus XmSparse_BsrSet(XmSparseBsr* b, int64_t i, int64_t j, double value);

/**
 * @brief 校验块稀疏矩阵的结构合法性。[STABLE]
 * @param[in] b 待校验的块稀疏结构（只读）。
 * @return XmStatus 合法返回 XM_OK。
 * @retval XM_BAD_PARAM 结构非法：`structSize` 不匹配、块尺寸非正、维度 / 块数为负、
 *                    块行指针长度不符 / 非单调 / 首项非 0 / 末项不等于块数、
 *                    块列索引越界或块行内非严格升序、I32 结构里出现 > INT32_MAX−1
 *                    的索引、`blockValues` 与块数不匹配，或块数据含 NaN。
 * @note **±Inf 不判错**（允许的极限值）；**NaN 判坏参数**（03 篇 §5.1）。
 * @note 块行数 = `ceil(logicalRows / blockRows)`；块列数 = `ceil(logicalCols / blockCols)`。
 * @note `colIdx` 是**容量缓冲**：已用段长度 = `nnzBlocks`，只校验已用段。
 * @see XmSparse_BsrAlloc()
 */
XmStatus XmSparse_ValidateBsr(const XmSparseBsr* b);

/**
 * @brief 带状 → CSR 的**两段式第一段**：查询目标 CSR 的需求量。[STABLE]
 * @param[in]  b              源带状结构（只读；须通过 `XmSparse_ValidateBand`）。
 * @param[in]  type           目标 CSR 的索引宽度（I32 或 I64）。
 * @param[out] requiredNnz    需求的非零元个数（失败时不写）。
 * @param[out] requiredBytes  需求的索引 + 值字节数（可为 NULL；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM b 为空 / 结构非法、requiredNnz 为空、索引宽度非法，
 *                    或行数大到行指针长度（`rows + 1`）溢出。
 * @note **需求数 = 带内位置数**（不是"值非零的个数"）：带状存储在带上是**稠密**的
 *       ⇒ 转换**不丢弃带内的零值** ⇒ 目标 CSR 的 `nnz` 与带内位置数**逐项相等**。
 * @note `requiredBytes` 按 `type` 给出的**目标索引宽度**计（行指针 `rows + 1` 项 +
 *       列索引 `requiredNnz` 项 + 值 `requiredNnz` 项 × 8 字节）。
 * @see XmSparse_BandToCsr()
 */
XmStatus XmSparse_BandToCsrAsk(const XmSparseBand* b, XmIndexType type, int64_t* requiredNnz,
                                int64_t* requiredBytes);

/**
 * @brief 带状 → CSR 的**两段式第二段**：转换本体。[STABLE]
 * @param[in]  b       源带状结构（只读；须通过 `XmSparse_ValidateBand`）。
 * @param[out] dst     目标 CSR（须由调用方按 `XmSparse_BandToCsrAsk` 的需求预分配）。
 * @param[out] written 实际写入的非零元个数（成功时写；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM b / dst / written 为空，b 非法，目标不是 CSR，维度不匹配，
 *                    目标缓冲长度不足，或"有值 / 仅结构"状态不一致。
 * @retval XM_OVERFLOW dst 的容量 < 需求数 ⇒ **在 `written` 写需求数**，dst 不被写入。
 * @retval XM_UNSUPPORTED dst 的格式不是 CSR。
 * @note **位精确搬运**（03 篇 §8 范式 1）：只复制元素、不做任何算术与舍入 ⇒ 误差恒为 0
 *       ⇒ 目标 CSR 的每个元素与源带状元素**逐元素位模式相等**。
 * @note **带内零值不丢弃**：带状在带上稠密 ⇒ 目标 CSR 收录**全部带内位置**
 *       （含值为 0 的位置）⇒ `nnz` = 带内位置数（丢弃零值需要浮点相等判断，22 篇 §4 禁之）。
 * @note **不改变编号**（08 篇 §4.4 前提 2）：转换前后非零元位置逐位相同。
 * @see XmSparse_BandToCsrAsk()
 */
XmStatus XmSparse_BandToCsr(const XmSparseBand* b, XmSparseMatrix* dst, int64_t* written);

/**
 * @brief 块稀疏 → CSR 的**两段式第一段**：查询目标 CSR 的需求量。[STABLE]
 * @param[in]  b              源块稀疏结构（只读；须通过 `XmSparse_ValidateBsr`）。
 * @param[in]  type           目标 CSR 的索引宽度（I32 或 I64）。
 * @param[out] requiredNnz    需求的非零元个数（失败时不写）。
 * @param[out] requiredBytes  需求的索引 + 值字节数（可为 NULL；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM b 为空 / 结构非法、requiredNnz 为空、索引宽度非法，
 *                    或逻辑行数大到行指针长度（`logicalRows + 1`）溢出。
 * @note **需求数 = 已存块覆盖的逻辑位置数**（含块内值为 0 的位置；**未存块不计入**
 *       —— 未存块是结构性零，与"块内的一个 0"不是同一件事）。
 * @note `requiredBytes` 按 `type` 给出的**目标索引宽度**计（行指针 `logicalRows + 1` 项 +
 *       列索引 `requiredNnz` 项 + 值 `requiredNnz` 项 × 8 字节）。
 * @see XmSparse_BsrToCsr()
 */
XmStatus XmSparse_BsrToCsrAsk(const XmSparseBsr* b, XmIndexType type, int64_t* requiredNnz,
                               int64_t* requiredBytes);

/**
 * @brief 块稀疏 → CSR 的**两段式第二段**：转换本体。[STABLE]
 * @param[in]  b       源块稀疏结构（只读；须通过 `XmSparse_ValidateBsr`）。
 * @param[out] dst     目标 CSR（须由调用方按 `XmSparse_BsrToCsrAsk` 的需求预分配）。
 * @param[out] written 实际写入的非零元个数（成功时写；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM b / dst / written 为空，b 非法，目标不是 CSR，维度不匹配，
 *                    目标缓冲长度不足，或"有值 / 仅结构"状态不一致。
 * @retval XM_OVERFLOW dst 的容量 < 需求数 ⇒ **在 `written` 写需求数**，dst 不被写入。
 * @retval XM_UNSUPPORTED dst 的格式不是 CSR。
 * @note **位精确搬运**（03 篇 §8 范式 1）：只复制元素、不做任何算术与舍入 ⇒ 误差恒为 0
 *       ⇒ 目标 CSR 的每个元素与源块稀疏元素**逐元素位模式相等**。
 * @note **尾部残块的填充部分不进入目标**（它是填充，不是矩阵元素）：只收录
 *       `i < logicalRows` 且 `j < logicalCols` 的位置。
 * @note **块行内列索引升序 ⇒ 目标每行的列索引严格升序**（`dst->sorted = 1`）。
 * @see XmSparse_BsrToCsrAsk()
 */
XmStatus XmSparse_BsrToCsr(const XmSparseBsr* b, XmSparseMatrix* dst, int64_t* written);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPARSE_FORMATS_H */
