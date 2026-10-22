/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Array.h
 *  模块:   platform（L11 数值平台） / array（多维数组与 stride 视图）
 *  职责:   元素类型枚举、定长 stride 视图描述符与视图类（零拷贝）操作
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 步长以"元素个数"计，不是字节**：视图描述符要在 dtype 转换后仍然
 *      成立，字节步长会随元素宽度改变而失效（同一个描述符在 f32/f64 下含义
 *      不同 ⇒ 换算点散落各处）。元素步长让"换算"退化成一次乘法，且与 L3 的
 *      `XmMatrixView` 同一口径（07 篇 §2.1 R2）。
 *
 *      **R2 视图是**非拥有型 POD**，但带 owner/retain/release 三元组**：
 *      `XmArrayView` 本身不分配内存，可由调用方直接构造；但当它派生自
 *      `XmBuffer` 时，需要表达"视图持有缓冲的一份引用"。本层**不用**
 *      `shared_ptr`（01 篇 §5：公共 API 边界零裸指针所有权；22 篇 §6：数值
 *      对象应当是值语义）⇒ 用三元组把"资源句柄"与"数值对象"分开。
 *
 *      **R3 视图没有析构 ⇒ 引用必须显式释放**：`XmArrayView` 是 POD，C ABI
 *      边界不允许 C++ 析构函数 ⇒ 缓冲引用的释放只能由调用方显式调用
 *      `XmPlatform_ArrayViewRelease()`。本层**不假装**能自动回收（22 篇 §6）。
 *      这是"零拷贝不是免费的"（15 篇 §1.4）的具体代价，写在这里而不是藏在
 *      实现里。
 *
 *      **R4 视图类操作一律零拷贝**：`slice` / `permute` / `reshape`（连续时）/
 *      `expand_dims` / `squeeze` / `broadcast_to` 只改**元数据**，不改数据。
 *      必然拷贝的操作**另起 API 且名字带 `_Copy` 后缀**（15 篇 §4.2 的纪律：
 *      "每个必然拷贝的操作，其 API 名称必须带可辨识的标记"）⇒ 调用方从名字
 *      就能看出有没有拷贝，不必读文档。
 *
 *      **R5 本层不实现任何数学**（24 篇 §2）：本头只有容器语义与布局算术，
 *      不含任何数值算法；`Cast` 是**类型转换**（含舍入），不是数学运算。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（XmStatus 与错误码）、core/precision（XmErrBound）
 *  导出:   XmDType、XM_MAX_DIMS、XM_ARRAY_FLAG_*、XmBufferRetainFn、
 *          XmBufferReleaseFn、XmArrayView、XmPlatform_MakeArrayView、
 *          XmPlatform_ValidateArrayView、XmPlatform_ArrayElementCount、
 *          XmPlatform_ArrayBytes、XmPlatform_ArraySlice、XmPlatform_ArrayPermute、
 *          XmPlatform_ArrayReshape、XmPlatform_ArrayExpandDims、
 *          XmPlatform_ArraySqueeze、XmPlatform_ArrayBroadcastTo、
 *          XmPlatform_ArrayAsContiguousCopy、XmPlatform_ArrayCastBytes、
 *          XmPlatform_ArrayCastCopy、XmPlatform_ArrayViewRelease
 *  不变量: 步长恒以元素计；视图的 dims 恒 >= 0；ndim 恒落在 [0, XM_MAX_DIMS]；
 *          视图类操作不分配任何内存（零拷贝）；`owner == NULL` 时 retain/release
 *          恒为 NULL；失败路径一律不写出参（22 篇 §3.1）
 *  线程:   immutable（全部为纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L11-T1：L11 数值平台——容器与 stride 视图）
 *============================================================================*/
#ifndef XMATH_PLATFORM_ARRAY_H
#define XMATH_PLATFORM_ARRAY_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 元素类型（枚举即 ABI：值固定，只追加，不重排） [STABLE]
typedef enum XmDType {
    XM_DTYPE_F32  = 0, ///< 32 位 IEEE-754 浮点（存储宽度 4 字节）
    XM_DTYPE_F64  = 1, ///< 64 位 IEEE-754 浮点（存储宽度 8 字节；默认档）
    XM_DTYPE_I32  = 2, ///< 32 位有符号整数（存储宽度 4 字节）
    XM_DTYPE_I64  = 3, ///< 64 位有符号整数（存储宽度 8 字节）
    XM_DTYPE_BOOL = 4, ///< 布尔（存储宽度 1 字节，取值仅 0 / 1）
    /// **非法 / 未指定的 dtype 哨兵**；本层**任何**入口都不接受它 ⇒ 恒判
    /// `XM_BAD_PARAM`。[STABLE]
    /// @note **为什么需要这个显式哨兵**（2026-10-23 实测）：公共 API 以 `XmDType`
    ///       传 dtype，而"dtype 不可用 ⇒ `XM_BAD_PARAM`"这条承诺在 C++ 里
    ///       **无法良定义地表达**——读取一个取值域之外的枚举值本身就是未定义
    ///       行为（UBSan 实测判红：`load of value 99, which is not a valid value
    ///       for type 'XmDType'`）⇒ 负路径要么写 UB，要么无路可走。
    /// @note 给出哨兵后：该承诺既**良定义**（传哨兵是合法操作）又**可测**
    ///       （层内测试可直接传 `XM_DTYPE_INVALID`），且 C 调用方能合法表达
    ///       "我没有可用 dtype"，不必依赖未定义行为。
    /// @note 枚举值只增不改（ABI）；本值紧邻 `XM_DTYPE_BOOL`，**不得**复用。
    XM_DTYPE_INVALID = 5
} XmDType;

/// 公共 ABI 支持的最大维数 [STABLE]
/// @note 维数超过本值 ⇒ `XM_BAD_PARAM`；本值是**工程选择**（15 篇 §1.5 登记为
///       可推翻项），不是数学限制。
#define XM_MAX_DIMS 8

/* ABI 冻结纪律（22 篇 §2.1 布局稳定 + ABI 门禁 G5 的建模能力）：
   公共结构体里的**固定长度数组**必须把维度写成**字面量**——ABI 快照门禁只建模
   字面量维度，遇到宏维度会记成"解析缺口"⇒ G5 退出码 2（结论不可信）。
   全仓公共结构体一律如此（`reserved[7]` / `state[8]` …），本层曾用
   `XM_MAX_DIMS` 做维度 ⇒ 被 G5 点名 3 处解析缺口（2026-10-23 实测）。
   下面的编译期断言把"宏"与"字面量"钉死：改宏而不改结构体（或反之）⇒ **编译
   期报错**，不会悄悄漂成两个不同的 ABI。 */
#if XM_MAX_DIMS != 8
#error "XM_MAX_DIMS 必须与 XmArrayView / XmSerializeDesc 的固定数组维度一致（当前 8）"
#endif

/// 视图含 0 步长的广播维 [STABLE]
#define XM_ARRAY_FLAG_BROADCAST  0x0001u
/// 视图为 C 连续（行主序且无空隙） [STABLE]
#define XM_ARRAY_FLAG_CONTIGUOUS 0x0002u
/// 视图由 permute 产生（stride 已重排） [STABLE]
#define XM_ARRAY_FLAG_TRANSPOSED 0x0004u
/// 视图持有自有缓冲的一份引用（owner 有效） [STABLE]
#define XM_ARRAY_FLAG_OWNED       0x0008u

/// 缓冲引用计数 +1 的回调类型 [STABLE]
/// @param[in] owner 缓冲句柄（视图的 `owner` 字段原样传入）。
/// @return 同一缓冲句柄（便于链式表达）；失败时返回 NULL。
typedef void* (*XmBufferRetainFn)(void* owner);

/// 缓冲引用计数 -1 的回调类型 [STABLE]
/// @param[in] owner 缓冲句柄（视图的 `owner` 字段原样传入）。
/// @note 引用计数归零时释放缓冲；`owner == NULL` 时回调不会被调用。
typedef void (*XmBufferReleaseFn)(void* owner);

/**
 * 多维数组视图：定长 stride 描述符，不拥有内存。[STABLE]
 * @note **步长以元素个数计**（不是字节）：元素 `(i0, …, iN)` 的存储偏移恒为
 *       `Σ ik * strides[k]`（以元素计）。
 * @note **生命周期**：本结构体是 POD，无析构 ⇒ 派生自 `XmBuffer` 的视图必须由
 *       调用方显式调用 `XmPlatform_ArrayViewRelease()` 归还那一份引用。
 * @note `owner == NULL` ⇒ 本视图**不延长**外部缓冲区的寿命（15 篇 §4.3）。
 */
typedef struct XmArrayView {
    uint32_t         structSize;    ///< 调用方必须填 sizeof(XmArrayView)
    XmDType          dtype;         ///< 元素类型；data 的解释方式
    int32_t          ndim;          ///< 维数；0 = 标量；1..XM_MAX_DIMS
    int64_t          dims[8];       ///< 各维长度；恒 >= 0（维度 = XM_MAX_DIMS）
    int64_t          strides[8];    ///< 各维步长（**以元素计**）（维度 = XM_MAX_DIMS）
    const void*      data;          ///< 元素基址（视图内首元素）；空视图可为 NULL
    void*            owner;         ///< 缓冲句柄；NULL = 借用外部内存
    XmBufferRetainFn retain;        ///< 增加缓冲引用计数；owner==NULL 时为 NULL
    XmBufferReleaseFn release;      ///< 释放缓冲引用；owner==NULL 时为 NULL
    uint32_t         flags;         ///< 标志位；见 XM_ARRAY_FLAG_*
    uint8_t          reserved[4];   ///< 保留；必须置 0（22 篇 §2.1 布局稳定）
} XmArrayView;

/**
 * @brief 构造 C 连续的行主序视图（零拷贝，不分配内存）。[STABLE]
 * @param[in]  dtype 元素类型。
 * @param[in]  dims  各维长度（ndim > 0 时必须非空）；恒须 >= 0。
 * @param[in]  ndim  维数；0 = 标量（此时 dims 可为 NULL）；上限 XM_MAX_DIMS。
 * @param[in]  data  元素基址（调用方所有）；元素总数为 0 时可为 NULL。
 * @param[out] out   产出的视图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空；dtype 不可用（仅接受 F32/F64/I32/I64/BOOL，`XM_DTYPE_INVALID` 亦不接受）；ndim 越界；dims 为空但 ndim > 0；
 *         维长为负；尺寸乘积溢出 int64。
 * @note 步长按行主序推导：`strides[ndim-1] = 1`，`strides[k] = dims[k+1] * strides[k+1]`。
 * @note 视图**不拥有** data：调用方在视图失效前不得释放或重分配该内存。
 * @see XmPlatform_ValidateArrayView()
 */
XmStatus XmPlatform_MakeArrayView(XmDType dtype, const int64_t* dims, int32_t ndim, void* data,
                                   XmArrayView* out);

/**
 * @brief 校验视图描述符的合法性。[STABLE]
 * @param[in] view 待校验视图。
 * @return XmStatus 合法返回 XM_OK。
 * @retval XM_BAD_PARAM view 为空；structSize 不匹配；dtype 不可用（仅接受 F32/F64/I32/I64/BOOL，`XM_DTYPE_INVALID` 亦不接受）；ndim 越界；
 *         维长为负；步长为负；元素总数非 0 而 data 为空。
 * @note 本函数**不**校验 `reserved` 是否为 0（保留字段不参与语义）。
 * @see XmPlatform_MakeArrayView()
 */
XmStatus XmPlatform_ValidateArrayView(const XmArrayView* view);

/**
 * @brief 查询视图的元素总数。[STABLE]
 * @param[in]  view 视图。
 * @param[out] out  元素总数（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM view 或 out 为空；视图非法；尺寸乘积溢出 int64。
 * @note 空视图（任一维长度为 0 或 ndim == 0）的元素总数为 0。
 * @see XmPlatform_ArrayBytes()
 */
XmStatus XmPlatform_ArrayElementCount(const XmArrayView* view, int64_t* out);

/**
 * @brief 查询视图按行主序物化后占用的字节数。[STABLE]
 * @param[in]  view 视图。
 * @param[out] out  字节数（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM view 或 out 为空；视图非法；字节数溢出 int64。
 * @note 该值是 `XmPlatform_ArrayAsContiguousCopy()` 所需的最小缓冲大小。
 * @see XmPlatform_ArrayAsContiguousCopy()
 */
XmStatus XmPlatform_ArrayBytes(const XmArrayView* view, int64_t* out);

/**
 * @brief 取子块（切片）视图（**零拷贝**）。[STABLE]
 * @param[in]  src    源视图。
 * @param[in]  starts 各维起始下标（ndim 个）；恒须落在该维范围内。
 * @param[in]  counts 各维长度（ndim 个）；恒须 >= 0 且不越界。
 * @param[out] out    产出的切片视图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / starts / counts / out 为空；视图非法；子块越界。
 * @note 步长沿用源视图（因此转置 / 广播视图也可切片）；产出视图的 `data`
 *       指向原缓冲**区内**被切出的首元素（仍在原缓冲内 ⇒ 零拷贝的直接证据）。
 * @see XmPlatform_ArrayPermute()
 */
XmStatus XmPlatform_ArraySlice(const XmArrayView* src, const int64_t* starts, const int64_t* counts,
                                XmArrayView* out);

/**
 * @brief 按给定轴序重排视图（**零拷贝**）。[STABLE]
 * @param[in]  src   源视图。
 * @param[in]  order 轴序（ndim 个，取值必须是 0..ndim-1 的一个排列）。
 * @param[out] out   产出的重排视图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / order / out 为空；视图非法；order 不是排列。
 * @note `out->dims[i] = src->dims[order[i]]`，`out->strides[i] = src->strides[order[i]]`；
 *       产出视图带 `XM_ARRAY_FLAG_TRANSPOSED` 标志。
 * @see XmPlatform_ArraySlice()
 */
XmStatus XmPlatform_ArrayPermute(const XmArrayView* src, const int32_t* order, XmArrayView* out);

/**
 * @brief 改变视图形状（**连续时零拷贝**）。[STABLE]
 * @param[in]  src  源视图。
 * @param[in]  dims 目标各维长度（ndim 个）；恒须 >= 0。
 * @param[in]  ndim 目标维数；上限 XM_MAX_DIMS。
 * @param[out] out  产出的视图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / dims / out 为空；视图非法；维长为负；
 *         元素总数与源视图不等；源视图**非 C 连续**。
 * @note 非连续视图的 reshape **必然拷贝** ⇒ 本接口**不提供**该路径
 *       （15 篇 §5：不可静默拷贝）；需要物化请显式调用
 *       `XmPlatform_ArrayAsContiguousCopy()`。
 * @see XmPlatform_ArrayAsContiguousCopy()
 */
XmStatus XmPlatform_ArrayReshape(const XmArrayView* src, const int64_t* dims, int32_t ndim,
                                  XmArrayView* out);

/**
 * @brief 在指定轴插入长度为 1 的维（**零拷贝**）。[STABLE]
 * @param[in]  src  源视图。
 * @param[in]  axis 插入位置；0 <= axis <= src->ndim。
 * @param[out] out  产出的视图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / out 为空；视图非法；axis 越界；源已是 XM_MAX_DIMS 维。
 * @note 只改元数据：维数 +1，其余维的 dims / strides 原样保留。
 * @see XmPlatform_ArraySqueeze()
 */
XmStatus XmPlatform_ArrayExpandDims(const XmArrayView* src, int32_t axis, XmArrayView* out);

/**
 * @brief 去掉全部长度为 1 的维（**零拷贝**）。[STABLE]
 * @param[in]  src  源视图。
 * @param[out] out  产出的视图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / out 为空；视图非法。
 * @note 只改元数据；若全部维都被去掉，产出视图的 ndim 为 0（标量视图）。
 * @see XmPlatform_ArrayExpandDims()
 */
XmStatus XmPlatform_ArraySqueeze(const XmArrayView* src, XmArrayView* out);

/**
 * @brief 广播到目标形状（**零拷贝**，用 0 步长实现）。[STABLE]
 * @param[in]  src  源视图。
 * @param[in]  dims 目标各维长度（ndim 个）；恒须 >= 0。
 * @param[in]  ndim 目标维数；上限 XM_MAX_DIMS。
 * @param[out] out  产出的广播视图（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / dims / out 为空；视图非法；形状不可广播。
 * @note 广播规则（NumPy 语义）：从**尾维**对齐；源维长度为 1 而目标维长度
 *       不为 1 ⇒ 该维步长取 0；源维缺失（前置补维）⇒ 步长取 0。
 * @warning 广播视图的**二元运算结果必然拷贝**（物化），本层不提供广播算子。
 * @see XmPlatform_ArrayAsContiguousCopy()
 */
XmStatus XmPlatform_ArrayBroadcastTo(const XmArrayView* src, const int64_t* dims, int32_t ndim,
                                      XmArrayView* out);

/**
 * @brief 把视图物化成行主序连续缓冲（**必然拷贝**）。[STABLE]
 * @param[in]  src      源视图。
 * @param[out] dst      目标缓冲（调用方所有）；至少容纳
 *                      `XmPlatform_ArrayBytes()` 报告的字节数。
 * @param[in]  dstBytes 目标缓冲字节数；小于需求 ⇒ XM_BAD_PARAM。
 * @param[out] err      误差界（成功时恒被写入；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / dst / err 为空；视图非法；dstBytes 不足。
 * @note 本操作**按位精确**（只搬运字节，不做算术）⇒ `err` 恒为精确
 *       （abs = rel = 0）。
 * @note API 名带 `_Copy` 后缀 ⇒ 调用方从名字即可看出有拷贝（15 篇 §4.2）。
 * @see XmPlatform_ArrayBytes()
 */
XmStatus XmPlatform_ArrayAsContiguousCopy(const XmArrayView* src, void* dst, int64_t dstBytes,
                                           XmErrBound* err);

/**
 * @brief 查询按目标 dtype 物化所需的字节数。[STABLE]
 * @param[in]  src     源视图。
 * @param[in]  dstType 目标元素类型。
 * @param[out] out     所需字节数（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / out 为空；视图非法；dtype 不可用（仅接受 F32/F64/I32/I64/BOOL，`XM_DTYPE_INVALID` 亦不接受）；字节数溢出。
 * @see XmPlatform_ArrayCastCopy()
 */
XmStatus XmPlatform_ArrayCastBytes(const XmArrayView* src, XmDType dstType, int64_t* out);

/**
 * @brief 按目标 dtype 物化视图（**必然拷贝**，含舍入）。[STABLE]
 * @param[in]  src      源视图。
 * @param[in]  dstType  目标元素类型。
 * @param[out] dst      目标缓冲（调用方所有）；至少容纳
 *                      `XmPlatform_ArrayCastBytes()` 报告的字节数。
 * @param[in]  dstBytes 目标缓冲字节数；小于需求 ⇒ XM_BAD_PARAM。
 * @param[out] err      误差界（成功时恒被写入；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / dst / err 为空；视图非法；dtype 不可用（仅接受 F32/F64/I32/I64/BOOL，`XM_DTYPE_INVALID` 亦不接受）；
 *         dstBytes 不足；元素含 NaN 且目标为整数 / 布尔类型。
 * @retval XM_DOMAIN 元素超出目标类型的值域（如 f64 值超出 int32 范围）。
 * @note 转换矩阵与误差界（`err` 是**全数组最坏情形**的上界）：
 *       同类型 / f32→f64 / i32→i64 / i64→i32（值域内）/ bool→任意 ⇒ 精确
 *       （abs = rel = 0）；f64→f32 ⇒ abs = 2^-126、rel = 2^-24；
 *       i32/i64→f64 ⇒ abs = 0、rel = 2^-53；f32/f64→i32/i64（截断向零）⇒
 *       abs = 1、rel = 0；任意→bool ⇒ abs = +inf（误差界**未知**，03 篇 §3.3）。
 * @note 实现分两趟：先全量校验（值域 / NaN），再写缓冲 ⇒ 失败时**不写**
 *       目标缓冲的任何字节（22 篇 §3.1）。
 * @see XmPlatform_ArrayCastBytes()
 */
XmStatus XmPlatform_ArrayCastCopy(const XmArrayView* src, XmDType dstType, void* dst,
                                   int64_t dstBytes, XmErrBound* err);

/**
 * @brief 归还视图持有的缓冲引用（显式释放）。[STABLE]
 * @param[in,out] view 待释放的视图；成功后被重置为"借用外部内存"形态。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM view 为空。
 * @note `owner == NULL`（借用外部内存）时本函数是**空操作**：外部缓冲区的寿命
 *       归调用方，本层**不**代管（15 篇 §4.3）。
 * @warning 视图是 POD、无析构 ⇒ 派生自 `XmBuffer` 的视图**必须**由调用方显式
 *          调用本函数，否则缓冲的引用计数不归零（内存泄漏）。
 * @see XmPlatform_BufferView()
 */
XmStatus XmPlatform_ArrayViewRelease(XmArrayView* view);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_PLATFORM_ARRAY_H */
