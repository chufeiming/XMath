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
 *          `lda < cols` 一律判 XM_BAD_PARAM；失败路径一律不写出参
 *  线程:   immutable（全部为纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——外部缓冲区交入）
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
 * @note `lda` 是**行跨度**（列主序语义）：相邻两列首元素的元素间隔。
 */
typedef struct XmForeignView {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmForeignView)
    XmDType  dtype;      ///< 元素类型
    int64_t  rows;       ///< 行数；>= 0
    int64_t  cols;       ///< 列数；>= 0
    int64_t  lda;        ///< 行跨度；恒须 >= cols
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
 *         dtype 不可用（仅接受 F32/F64/I32/I64/BOOL，`XM_DTYPE_INVALID` 亦不接受）；行数 / 列数为负；lda < cols；元素总数非 0 而 data 为空；
 *         columnMajor 非 0（本接口只接受行主序）。
 * @note 产出视图的 `owner` / `retain` / `release` **恒为 NULL** ⇒ 本层
 *       **不延长**外部缓冲区的寿命（调用方须在视图失效前不得释放或重分配）。
 * @note 本路径假定外部缓冲**紧密排列**（行跨度 = `cols`）：`lda` 按设计是
 *       **列主序**的行跨度，在行主序语义下**不参与**地址计算。带行填充的
 *       行主序缓冲请自行构造视图（`XmPlatform_MakeArrayView` + 手工步长）。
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
 *         dtype 不可用（仅接受 F32/F64/I32/I64/BOOL，`XM_DTYPE_INVALID` 亦不接受）；行数 / 列数为负；lda < cols；columnMajor 为 0。
 * @retval XM_OVERFLOW dstBytes 不足：*needed 写入需求字节数。
 * @note **为什么这一条必然拷贝**：XMath 内部一律行主序（15 篇 §4.1），列主序
 *       缓冲区与行主序视图的内存访问顺序不同 ⇒ 转换是一次重排。
 * @warning 调用方义务：外部缓冲区须至少容纳 `lda * cols` 个元素（列主序的行
 *          跨度约定）；本层**无法**校验外部缓冲区的真实容量。
 * @warning 本接口的拷贝代价**必须**在基准名中标注（15 篇 §4.2）。
 * @see XmPlatform_ViewFromRowMajor()
 */
XmStatus XmPlatform_ViewFromColumnMajor(const XmForeignView* foreign, void* dst, int64_t dstBytes,
                                         XmArrayView* out, int64_t* needed);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_PLATFORM_INTEROP_H */
