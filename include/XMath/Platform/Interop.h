/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Interop.h
 *  模块:   platform（L11 数值平台） / interop（外部缓冲区交入）
 *  职责:   外部（BLAS / LAPACK / 调用方自有）行主序与列主序缓冲区的交入
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 两条路径必须用两个 API 名分开**：行主序 ⇒ 零拷贝视图；列主序 ⇒
 *      **必然拷贝**。合成一个"自动判断"的接口，调用方从名字上看不出有没有
 *      拷贝 ⇒ 基准与性能报告会失真（15 篇 §4.2 的纪律：必然拷贝的操作必须
 *      可辨识）。
 *
 *      **R2 XMath 内部一律行主序**（15 篇 §4.1）：单一存储序 ⇒ 每个算子的
 *      访存模式唯一 ⇒ 位级可复现成立；与 LAPACK 的差异用**显式转换**吸收，
 *      而不是"运行时可切换"的配置项。
 *
 *      **R3 外部缓冲区的寿命归调用方**：交入的视图 `owner` / `retain` /
 *      `release` 三元组皆空 ⇒ 本层**不延长**外部内存的寿命，也不假装能检测
 *      它是否已失效（15 篇 §4.3）。
 *
 *      **R4 不重新实现 LAPACK，只做交接**：与外部库计算结果的**位级一致不承诺**
 *      （03 篇 §6.1）。本层提供的是"把外部缓冲区接进本库的容器语义"这一步。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（XmStatus 与错误码）、platform/array（XmDType 与视图）
 *  导出:   XmForeignView、XmPlatform_ViewFromRowMajor、
 *          XmPlatform_ViewFromColumnMajor
 *  不变量: 交入的视图 `owner` / `retain` / `release` **恒为 NULL**；
 *          列主序语义下 `lda < rows`、行主序语义下 `lda < cols` 一律判
 *          XM_BAD_PARAM；失败路径一律不写出参
 *  线程:   immutable（全部为纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——外部缓冲区交入）
 *      2026-10-25  rev2  **列主序路径的跨度下界与容量口径一并订正**
 *                      （26 篇 **A-198**（容量口径撒谎 ⇒ 越界读）+ **A-199**（契约
 *                      欠约束 ⇒ 静默算错），W-N7i 落地）：① **容量口径**由「`lda`
 *                      与 `cols` 的乘积」改为 `(cols - 1) * lda + rows` 个元素 ⇒ 与
 *                      `Core/Layout.h` 的同一口径**逐字一致**（两个公共头不再各说
 *                      各话）；② **跨度下界**由「不小于 `cols`」收紧为「不小于
 *                      `rows`」⇒ 与同仓行主序侧的 `ldc` 下界**对称**（统一为
 *                      「跨度 ≥ 该跨度方向上块的自身长度」）⇒ ⇒ **可接受的输入
 *                      集合收紧（行为变更）**：落在「`cols` ≤ `lda` < `rows`」的
 *                      调用方现在被判 `XM_BAD_PARAM` ⇒ ⇒ **仓外快照作废**（外部
 *                      调用方按旧口径写的调用点失效）⇒ 公共 API 签名与 ABI
 *                      **零漂移**（只改校验与注释）。
 *============================================================================*/
#ifndef XMATH_PLATFORM_INTEROP_H
#define XMATH_PLATFORM_INTEROP_H

#include "XMath/Core/Status.h"
#include "XMath/Platform/Array.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * 外部（BLAS / LAPACK / 调用方自有）矩阵缓冲区的描述。[STABLE]
 * @note 调用方必须填 `structSize`；尾部 `reserved` 保证 `sizeof` 固定
 *       （22 篇 §2.1 布局稳定）。
 * @note `lda` 是**行跨度**，**按所声明的存储序解读**：列主序 ⇒ 相邻两列首元素的
 *       元素间隔，须不小于 `rows`（否则相邻列重叠 ⇒ 静默算错）；行主序 ⇒ 相邻两行
 *       首元素的元素间隔，须不小于 `cols`（紧密排列时恰为 `cols`）。
 */
typedef struct XmForeignView {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmForeignView)
    XmDType  dtype;      ///< 元素类型
    int64_t  rows;       ///< 行数；>= 0
    int64_t  cols;       ///< 列数；>= 0
    int64_t  lda;        ///< 行跨度；列主序语义下须 >= rows，行主序语义下须 >= cols
    void*    data;       ///< 外部缓冲区基址；本层**不拥有**
    uint8_t  columnMajor;///< 1 = 列主序（LAPACK / BLAS）；0 = 行主序
    uint8_t  reserved[7];///< 保留；必须置 0
} XmForeignView;

/**
 * @brief 把**行主序**的外部缓冲区接成视图（**零拷贝**）。[STABLE]
 * @param[in]  foreign 外部缓冲区描述。
 * @param[out] out     产出的视图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM foreign / out 为空；foreign->structSize 不匹配；
 *         dtype 不可用（仅接受 F32/F64/I32/I64/BOOL，`XM_DTYPE_INVALID` 亦不接受）；行数 / 列数为负；
 *         **行主序语义下** `lda < cols`（行跨度须容纳一行）；元素总数非 0 而 data 为空；
 *         columnMajor 非 0（本接口只接受行主序）。
 * @note 产出视图的 `owner` / `retain` / `release` **恒为 NULL** ⇒ 本层
 *       **不延长**外部缓冲区的寿命（调用方须在视图失效前不得释放或重分配）。
 * @note 本路径假定外部缓冲**紧密排列**（行跨度 = `cols`）：`lda` 在**行主序语义**下
 *       解读为该缓冲的**行跨度**（须不小于 `cols`），**不参与**地址计算；`lda` 在
 *       **列主序语义**下的含义（须不小于 `rows`）见 `XmPlatform_ViewFromColumnMajor()`。
 *       带行填充的行主序缓冲请自行构造视图（`XmPlatform_MakeArrayView` + 手工步长）。
 * @see XmPlatform_ViewFromColumnMajor()
 */
XmStatus XmPlatform_ViewFromRowMajor(const XmForeignView* foreign, XmArrayView* out);

/**
 * @brief 把**列主序**的外部缓冲区接成**行主序**视图（**必然拷贝**）。[STABLE]
 * @param[in]  foreign  外部缓冲区描述（columnMajor 须为 1）。
 * @param[out] dst      目标缓冲（调用方所有）；至少容纳
 *                      `rows * cols * 元素宽度` 字节。
 * @param[in]  dstBytes 目标缓冲字节数；不足 ⇒ XM_OVERFLOW。
 * @param[out] out      产出的行主序视图（失败时不写）。
 * @param[out] needed   需求字节数（XM_OVERFLOW 时**必须**写；成功时写实际需求
 *                      字节数；其余失败不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM foreign / out / needed 为空；foreign->structSize 不匹配；
 *         dtype 不可用（仅接受 F32/F64/I32/I64/BOOL，`XM_DTYPE_INVALID` 亦不接受）；行数 / 列数为负；
 *         **列主序语义下** `lda < rows`（行跨度须容纳一列）；columnMajor 为 0。
 * @retval XM_OVERFLOW dstBytes 不足：*needed 写入需求字节数。
 * @note **为什么这一条必然拷贝**：XMath 内部一律行主序（15 篇 §4.1），列主序
 *       缓冲区与行主序视图的内存访问顺序不同 ⇒ 转换是一次重排。
 * @note **跨度下界为什么是 `rows`**：`lda` 是**相邻两列首元素的元素间隔** ⇒ 若
 *       `lda < rows`，列 c 的末元素会落进列 c+1 的首元素区间 ⇒ **相邻列重叠** ⇒
 *       重排读到的不是矩阵而是错位的内存（**静默算错**，不报错）⇒ 契约取
 *       「**跨度 ≥ 该跨度方向上块的自身长度**」（列主序的块 = 列，块长 = `rows`）⇒
 *       ⇒ 与 `Core/Layout.h` 行主序侧目标跨度的 `ldc` 下界**对称**（26 篇 A-199）。
 * @warning 调用方义务：外部缓冲区须至少容纳 `(cols - 1) * lda + rows` 个元素（列主序的行
 *          跨度约定；与 `Core/Layout.h` 的同一口径**逐字一致**）；本层**无法**校验外部
 *          缓冲区的真实容量。
 * @warning 本接口的拷贝代价**必须**在基准名中标注（15 篇 §4.2）。
 * @see XmPlatform_ViewFromRowMajor()
 */
XmStatus XmPlatform_ViewFromColumnMajor(const XmForeignView* foreign, void* dst, int64_t dstBytes,
                                         XmArrayView* out, int64_t* needed);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_PLATFORM_INTEROP_H */
