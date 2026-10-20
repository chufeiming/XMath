/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Class.h
 *  模块:   core（L0 底座） / class（库类型分类与能力查询）
 *  职责:   12 层 + 2 横切层的类型分类，以及按类型/按库的能力查询
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R22 枚举代替 RTTI**：库类型是数据而非类型系统特性——枚举可序列化、可跨
 *      ABI、可在 switch 里被编译器检查覆盖度。禁 RTTI 是内核纪律，类型分类若
 *      依赖 dynamic_cast 就等于把纪律从后门放进来。
 *
 *      **R23 枚举值即 ABI**：值固定不重排，新增类只能追加到末尾——否则按旧
 *      快照序列化的数据读出来语义全错。
 *
 *      **R24 能力查询必须是"构建事实"而非"文档承诺"**：本库的可选加速后端
 *      （GMP/MPFR/FLINT/LAPACK/CUDA）默认全部关闭，"某功能是否存在"随构型变化。
 *      把能力做成可查询的位掩码，调用方就不必靠"试调用看返回什么"来探测——尤其
 *      是不必靠"捕 XM_UNSUPPORTED 再判"这种丑陋的反向探测。
 *------------------------------------------------------------------------------
 *  依赖:   core/status
 *  导出:   XmClass、XmCapability、XM_CAP_*、XM_CLASS_COUNT、XmClass_Text、
 *          XmClass_IsLayer、XmClass_IsCrossCutting、XmClass_Capabilities、
 *          XmClass_HasCapability、Xm_Library_Capabilities、XmClass_List
 *  不变量: 枚举值单调递增追加；XM_CLASS_INVALID == 0；
 *          XM_CLASS_COUNT == 枚举值个数；XmClass_Text 恒非 NULL（未登记值返回哨兵文本）
 *  线程:   immutable（纯查表，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/
#ifndef XMATH_CORE_CLASS_H
#define XMATH_CORE_CLASS_H

#include "XMath/Core/Status.h"

#include <stdbool.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 库类型分类（12 层 + 2 横切层；值固定，只追加，见盒式头 R23） [STABLE]
typedef enum XmClass {
    XM_CLASS_INVALID  = 0,   ///< 无效类（零值哨兵，用于错误与未初始化）
    XM_CLASS_CORE     = 1,   ///< L0 Core 底座：状态码/内存/诊断/版本/线程/精度策略
    XM_CLASS_ARITH    = 2,   ///< L0 精确与任意精度算术
    XM_CLASS_SYMBOLIC = 3,   ///< L2 符号代数对接层
    XM_CLASS_LINALG   = 4,   ///< L3 稠密线性代数
    XM_CLASS_SPARSE   = 5,   ///< L4 稀疏与图
    XM_CLASS_OPTIM    = 6,   ///< L5 优化算法
    XM_CLASS_NUMERIC  = 7,   ///< L6 数值方法
    XM_CLASS_SPECIAL  = 8,   ///< L7 特殊函数
    XM_CLASS_STATS    = 9,   ///< L8 随机数与统计
    XM_CLASS_AUTODIFF = 10,  ///< L9 自动微分
    XM_CLASS_GEOMETRY = 11,  ///< L10 计算几何
    XM_CLASS_PLATFORM = 12,  ///< L11 数值平台与互操作
    XM_CLASS_VERIFY   = 13,  ///< 横切：可验证计算（球算术/区间算术）
    XM_CLASS_GPU      = 14   ///< 横切：GPU 加速
} XmClass;

/// 能力位掩码（按类型或按库查询；位值只追加不复用） [STABLE]
typedef uint32_t XmCapability;

/// 无任何能力
#define XM_CAP_NONE            0x0000u  ///< 空掩码
#define XM_CAP_EXACT_ARITH     0x0001u  ///< 精确整数/有理数算术
#define XM_CAP_MULTIPRECISION  0x0002u  ///< 任意精度浮点（需 MPFR 等后端）
#define XM_CAP_INTERVAL        0x0004u  ///< 区间算术/有界结果
#define XM_CAP_AUTODIFF        0x0008u  ///< 自动微分
#define XM_CAP_SPARSE          0x0010u  ///< 稀疏矩阵与图算法
#define XM_CAP_BLAS            0x0020u  ///< BLAS/LAPACK 稠密分解加速
#define XM_CAP_GPU             0x0040u  ///< GPU 加速
#define XM_CAP_CERTIFIED       0x0080u  ///< 可给出先验误差界（可验证结果）
#define XM_CAP_BIT_REPRODUCIBLE 0x0100u ///< 位级可复现（严格 FP 模式下的结果可跨机比对）

/**
 * @brief 库类型的稳定文本（诊断与转储用）。[STABLE]
 * @param[in] cls 库类型。
 * @return 静态字符串，调用方禁止释放。
 * @retval 未登记的类 → 返回 `XM_CLASS_UNKNOWN` 哨兵文本（**该串是字面量**）。
 * @note 文本只服务诊断，不承担语义；缺失文本不影响任何逻辑分支。
 * @see XmClass
 */
const char* XmClass_Text(XmClass cls);

/**
 * @brief 判断是否为 12 层堆栈中的正式层（排除横切层与无效类）。[STABLE]
 * @param[in] cls 库类型。
 * @return true 表示属于 12 层之一。
 * @see XmClass_IsCrossCutting()
 */
bool XmClass_IsLayer(XmClass cls);

/**
 * @brief 判断是否为横切层（可验证计算 / GPU）。[STABLE]
 * @param[in] cls 库类型。
 * @return true 表示属于横切层。
 * @note 横切层可被 12 层中的任一层依赖，依赖方向不受"只向下"约束。
 * @see XmClass_IsLayer()
 */
bool XmClass_IsCrossCutting(XmClass cls);

/**
 * @brief 查询指定库类型的能力位掩码。[STABLE]
 * @param[in] cls 库类型。
 * @return 能力位掩码（XM_CAP_* 的按位或；无效类返回 XM_CAP_NONE）。
 * @note 能力反映**本构型实际编进来的东西**（如 LAPACK 未链接则无 XM_CAP_BLAS）。
 * @see XmClass_HasCapability()
 */
XmCapability XmClass_Capabilities(XmClass cls);

/**
 * @brief 判断指定库类型是否具备某项能力。[STABLE]
 * @param[in] cls 库类型。
 * @param[in] cap 待查能力位（可传多个位的按位或，任一命中即为真）。
 * @return true 表示至少具备 cap 中的一项能力。
 * @see XmClass_Capabilities()
 */
bool XmClass_HasCapability(XmClass cls, XmCapability cap);

/**
 * @brief 查询整个库在当前构型下的能力并集。[STABLE]
 * @return 能力位掩码（全部库类型能力的按位或）。
 * @note 可选后端（GMP/MPFR/FLINT/LAPACK/CUDA）默认全部关闭，故本掩码随构型变化。
 * @see XmClass_Capabilities()
 */
XmCapability Xm_Library_Capabilities(void);

/// 库类型总数（含零值哨兵 XM_CLASS_INVALID）
/// @note 与枚举值一一对应且连续；由 TestHeaders 断言冻结
#define XM_CLASS_COUNT 15

/**
 * @brief 列出全部库类型（两段式）。[STABLE]
 * @param[out] buffer 接收库类型枚举值的缓冲（可空：只查询需求数）。
 * @param[in]  cap    buffer 容量（元素个数）。
 * @param[out] n      需求元素数（可空则报 XM_BAD_PARAM）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OVERFLOW cap 不足：**必须**在 *n 写入需求数；buffer 已写入的
 *         前 min(cap, 需求) 个元素**调用方不得依赖其内容**。
 * @retval XM_BAD_PARAM n 为空。
 * @note 两段式第一趟传 buffer=NULL、cap=0 取需求数，第二趟按需求数分配后重试。
 * @note 失败路径（XM_BAD_PARAM）**不写** buffer 与 *n（保持调用方原值）——
 *       两段式失败契约见 Status.h 盒式头 R2。
 * @see XmClass
 */
XmStatus XmClass_List(XmClass* buffer, int32_t cap, int32_t* n);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_CORE_CLASS_H */
