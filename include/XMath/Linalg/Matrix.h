/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Matrix.h
 *  模块:   linalg（L3 稠密线性代数） / matrix（存储与视图）
 *  职责:   零拷贝矩阵视图：行主序 / 列主序 / 转置 / panel，以及视图校验与物化
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 视图不拥有内存**：本层的调用方有两类——要矩阵本体的数值分析代码，与要
 *      矩阵视图的上层数值方法（线搜索要方向、隐式格式要雅可比）。只提供"稠密容器"
 *      会逼上层拷贝矩阵，只提供"裸指针 + 维度"又让 stride / 转置 / panel 三类真实
 *      需求无处安放。故本头给出**视图**（不拥有内存）+ **两段式分解结果**（调用方拥有
 *      输出缓冲）（07 篇 §2.1）。
 *
 *      **R2 stride 恒以"元素个数"计**（不是字节）：这样同一份视图描述在不同精度档下
 *      语义不变；代价是换算必须在调用方做一次显式乘法（07 篇 §2.1 末条）。
 *
 *      **R3 索引公式对转置视图同样成立**：本层采用的解读是——`rowStride` /
 *      `colStride` **恒描述逻辑视图自身**的行/列步距（以存储元素个数计），元素
 *      `(r, c)` 的存储偏移恒为 `r * rowStride + c * colStride`。07 篇 §2.1 规定
 *      "转置视图：rows/cols 互换、rowStride/colStride 互换"；按本解读，转置视图
 *      的步距已把转置折算进去，故索引公式**不带分支**，`transposed` 标记只承担
 *      "本视图由转置得到"的元信息职责（另一种"标记参与索引"的解读与 07 篇的步距
 *      互换规则不自洽——**上游澄清项见交付报告**）。
 *
 *      **R4 两个"只搬运不运算"的入口必须带误差界，且恒为 `{0, 0}`**：读一个元素
 *      与把视图物化成行主序缓冲都**只复制、不做任何算术与舍入** ⇒ 结果与源
 *      **逐位相同** ⇒ 误差**恒为 0**（03 篇 §3.1「上界为 0 的充要条件是可判定为
 *      精确」⇒ 这里**可以**给 0）。按 03 篇 §8 范式 1 的**例外形态①**（有值出参
 *      + 位精确搬运），必须带 `XmErrBound` 出参且恒填 `{0,0}`——这是**如实声明
 *      "精确"**，不是"省略误差界"（先例：L0-Core 的 `XmCore_CopyColumnMajorToRowMajor`）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision（误差界与可判定性类型）
 *  导出:   XmMatrixView、XmLinalg_MakeRowMajorView、XmLinalg_MakeColMajorView、
 *          XmLinalg_TransposeView、XmLinalg_PanelView、XmLinalg_ValidateView、
 *          XmLinalg_ViewAt、XmLinalg_ViewToRowMajor
 *  不变量: 视图的 data 永不由本层分配或释放；rowStride/colStride 恒 > 0；
 *          rows/cols 恒 >= 0；reserved 恒为 0
 *  线程:   immutable（视图本身只读；写入由调用方对其自有缓冲负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev2  `XmLinalg_ViewAt` / `XmLinalg_ViewToRowMajor` 加
 *                      `XmErrBound* err` 出参（**必填**；成功恒填 `{0,0}`，
 *                      失败不写）—— 03 篇 §8 范式 1 例外形态①（有值出参 + 位精确搬运）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_MATRIX_H
#define XMATH_LINALG_MATRIX_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 矩阵视图：不拥有内存的稠密矩阵描述。[STABLE]
 * @note **生命周期由调用方保证**：本层不分配、不释放 `data`，只借用（07 篇 §2.1）。
 * @note 步距以**元素个数**计；元素 `(r, c)` 的存储偏移恒为
 *       `r * rowStride + c * colStride`（见文件头 R3）。
 */
typedef struct XmMatrixView {
    double*  data;        ///< 元素基址；指向调用方缓冲，本层不分配、不释放
    int64_t  rows;        ///< 逻辑行数；>= 0
    int64_t  cols;        ///< 逻辑列数；>= 0
    int64_t  rowStride;   ///< 相邻两行首元素的元素间隔；> 0
    int64_t  colStride;   ///< 相邻两列首元素的元素间隔；> 0
    uint8_t  transposed;  ///< 0 = 直接存储；1 = 本视图由转置得到（元信息）
    uint8_t  reserved[7]; ///< 保留；必须置 0
} XmMatrixView;

/**
 * @brief 构造行主序视图。[STABLE]
 * @param[in]  data  元素基址（调用方所有）；可为 NULL 当且仅当 rows*cols == 0
 * @param[in]  rows  行数；>= 0
 * @param[in]  cols  列数；>= 0
 * @param[out] out   产出的视图（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空，或维度为负，或 data 为空但矩阵非空。
 * @note 行主序下 `rowStride = cols`、`colStride = 1`（07 篇 §2.1）。
 * @see XmLinalg_MakeColMajorView
 */
XmStatus XmLinalg_MakeRowMajorView(double* data, int64_t rows, int64_t cols, XmMatrixView* out);

/**
 * @brief 构造列主序视图。[STABLE]
 * @param[in]  data  元素基址（调用方所有）；可为 NULL 当且仅当 rows*cols == 0
 * @param[in]  rows  行数；>= 0
 * @param[in]  cols  列数；>= 0
 * @param[out] out   产出的视图（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空，或维度为负，或 data 为空但矩阵非空。
 * @note 列主序下 `rowStride = 1`、`colStride = rows`（07 篇 §2.1）。
 * @see XmLinalg_MakeRowMajorView
 */
XmStatus XmLinalg_MakeColMajorView(double* data, int64_t rows, int64_t cols, XmMatrixView* out);

/**
 * @brief 构造转置视图（零拷贝，不复制数据）。[STABLE]
 * @param[in]  src 源视图
 * @param[out] out 产出的转置视图（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src 或 out 为空，或 src 不是合法视图。
 * @note 07 篇 §2.1：rows/cols 互换、rowStride/colStride 互换、`transposed = 1`。
 * @warning 输出视图与 `src` **共享同一缓冲**：把两者同时作为写入型入口的输入与
 *          输出即别名，结果未定义（本层的写入型入口一律拒绝别名，见 07 篇 §2.1）。
 * @see XmLinalg_MakeRowMajorView
 */
XmStatus XmLinalg_TransposeView(const XmMatrixView* src, XmMatrixView* out);

/**
 * @brief 构造子块（panel）视图（零拷贝）。[STABLE]
 * @param[in]  src   源视图
 * @param[in]  row0  子块起始行；>= 0
 * @param[in]  col0  子块起始列；>= 0
 * @param[in]  rows  子块行数；>= 0
 * @param[in]  cols  子块列数；>= 0
 * @param[out] out   产出的子块视图（失败时不写）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src 或 out 为空，或子块越界。
 * @note 子块沿用源视图的步距（因此列主序源也支持）；`transposed` 标记沿用源视图。
 * @see XmLinalg_TransposeView
 */
XmStatus XmLinalg_PanelView(const XmMatrixView* src, int64_t row0, int64_t col0, int64_t rows,
                             int64_t cols, XmMatrixView* out);

/**
 * @brief 校验视图的合法性。[STABLE]
 * @param[in] v 待校验视图
 * @return XmStatus 合法返回 XM_OK。
 * @retval XM_BAD_PARAM v 为空，或 rows/cols 为负，或步距 <= 0，或 data 为空但矩阵非空。
 * @note 本函数**不**校验 `reserved` 是否为 0（保留字段的取值不参与语义）。
 * @see XmLinalg_MakeRowMajorView
 */
XmStatus XmLinalg_ValidateView(const XmMatrixView* v);

/**
 * @brief 读取视图的一个元素。[STABLE]
 * @param[in]  v   视图
 * @param[in]  r   行下标；0 <= r < v->rows
 * @param[in]  c   列下标；0 <= c < v->cols
 * @param[out] out 读到的元素值（失败时不写）
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；成功时恒被写入
 *                  `{0, 0}`；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v / out / err 为空，或下标越界，或视图非法。
 * @note **位精确搬运 ⇒ 误差恒为 0**：本操作只复制元素、不做任何算术（无舍入）
 *       ⇒ 读到的值与源元素**逐位相同**。故 `err` 恒为 `{abs = 0, rel = 0}`——
 *       这是**如实声明"精确"**，不是"省略误差界"（03 篇 §3.1）。
 * @see XmLinalg_ValidateView
 */
XmStatus XmLinalg_ViewAt(const XmMatrixView* v, int64_t r, int64_t c, double* out,
                          XmErrBound* err);

/**
 * @brief 把视图物化成行主序连续缓冲。[STABLE]
 * @param[in]  v   源视图
 * @param[out] dst 目标缓冲（调用方所有）；至少容纳 `v->rows * v->cols` 个 double
 * @param[out] err 误差界（**必填**：传 NULL ⇒ `XM_BAD_PARAM`；成功时恒被写入
 *                  `{0, 0}`；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM v / dst / err 为空，或视图非法。
 * @note 物化按**行优先、列序递增**的固定顺序拷贝 ⇒ 归约顺序固定（03 篇 §6.2）。
 * @note **位精确搬运 ⇒ 误差恒为 0**：本操作只复制元素、不做任何算术（无舍入）
 *       ⇒ 目标缓冲与源**逐位相同**。故 `err` 恒为 `{abs = 0, rel = 0}`——
 *       这是**如实声明"精确"**，不是"省略误差界"（03 篇 §3.1）。
 * @see XmLinalg_MakeRowMajorView
 */
XmStatus XmLinalg_ViewToRowMajor(const XmMatrixView* v, double* dst, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_LINALG_MATRIX_H */
