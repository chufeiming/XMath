/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Status.h
 *  模块:   core（L0 底座） / status（错误码）
 *  职责:   全库统一错误码、严重级与失败契约（冻结 ABI 面，枚举即 ABI）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 错误码即 ABI，段内序号只追加不复用**：错误码定义在公共头里，调用方
 *      会把它存进日志、跨进程传、写入回归快照。一经发布，改值即等于让所有旧记录
 *      语义错乱。故段内序号**只追加**：删除一个错误码不回收其序号（段号与序号
 *      都是**编号空间**，烧掉即烧掉），否则将来有人拿被删的序号派新含义，危害远
 *      大于"留下一个空洞"。同理，段号一旦发布也不重排——删掉段宏并不能回收这个
 *      号，只会让复用变得可能。
 *
 *      **R2 两段式失败契约是硬约束（写入/不写）**：形如
 *      `XmStatus F(..., T* buffer, int32_t cap, int32_t* n)` 的两段式调用，其
 *      **失败路径**是唯一会让调用方读到未初始化内存的路径（成功路径的出参归属是
 *      调用方的，出参"写不写"只在失败时才有歧义）。故本库规定：返回
 *      `XM_OVERFLOW` 时**必须**在 `*n` 写入需求数（调用方扩容是它唯一的下一步，
 *      无需求数则两段式退化），且**允许**写入前 `min(cap, 需求)` 个元素但调用方
 *      **不得依赖**其内容；返回**其它任何失败码**时**必须不写** `*n` 与 `buffer`
 *      （保持调用方原值）——因为"写 0"与"合法空结果"不可区分，调用方无从分辨。
 *      推论（调用侧义务）：`*n` 的值**只在 `XM_OK` 或 `XM_OVERFLOW` 时有意义**，
 *      判码在前、读 `*n` 在后是**必须**，不是风格偏好。
 *
 *      **R3 严重级按"调用方接下来该做什么"分档，而非按失败原因穷举**：MILD =
 *      可忽略的降级或可由调用方自行补救的容量问题；SERIOUS = 一次真实失败，结果
 *      不可信但库状态完好、调用方可回滚或重试；FATAL = 库状态不可信（如内存耗尽）。
 *      未登记的错误码一律按 SERIOUS 处理——让"忘记登记新码"表现为可诊断的严重错误，
 *      而不是被静默忽略（错误码表随 12 层增长，漏登记是常见人为失误）。
 *------------------------------------------------------------------------------
 *  依赖:   无（仅标准整型）
 *  导出:   XmStatus、XmSeverity、XM_STATUS_CAST、XM_MAKE_STATUS、XM_SUCCEEDED、
 *          XM_SEG_*、XM_OK 与 Core 段通用码、XmStatus_Text、XmStatus_Severity、
 *          XmStatus_Segment、XmStatus_Number
 *  不变量: 0 == XM_OK；段内序号单调递增且永不复用；XmStatus_Text 恒非 NULL；
 *          未登记错误码的严重级恒为 XM_SEV_SERIOUS
 *  线程:   immutable（纯查表，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/
#ifndef XMATH_CORE_STATUS_H
#define XMATH_CORE_STATUS_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 错误码（32 位：高 16 位模块段 + 低 16 位段内序号）
/// 约定：0 恒为成功（XM_OK）；非 0 由 XM_MAKE_STATUS(seg, no) 组装
typedef int32_t XmStatus;

/// 严重级（按"调用方接下来该做什么"分档，见盒式头 R3） [STABLE]
typedef enum XmSeverity {
    XM_SEV_NONE    = 0,   ///< 无错误（仅 XM_OK 使用）
    XM_SEV_MILD    = 1,   ///< 可忽略的降级或调用方可自行补救（未实现/后端缺失/容量不足）
    XM_SEV_SERIOUS = 2,   ///< 真实失败：结果不可信但库状态完好，调用方可回滚或重试（默认档）
    XM_SEV_FATAL   = 3    ///< 库状态不可信：调用方须放弃当前工作并重新初始化（如内存耗尽）
} XmSeverity;

/* ───────────────────────────────────────────────────────────────────────────
 * 模块段宏（错误码高 16 位）
 * 说明：段号与 12 层堆栈一一对应，另加 2 个横切层（Verify/GPU）。
 *       **段号是编号空间**：一经发布即固定，新增模块追加段号、不得重排；
 *       删除模块亦不回收段号（详见盒式头 R1）。
 * ──────────────────────────────────────────────────────────────────────── */
#define XM_SEG_CORE      0x0000  ///< L0 Core 底座（状态码/内存/诊断/版本/线程/精度策略）
#define XM_SEG_ARITH     0x0001  ///< L0 精确与任意精度算术
#define XM_SEG_SYMBOLIC  0x0002  ///< L2 符号代数对接层
#define XM_SEG_LINALG    0x0003  ///< L3 稠密线性代数
#define XM_SEG_SPARSE    0x0004  ///< L4 稀疏与图
#define XM_SEG_OPTIM     0x0005  ///< L5 优化算法
#define XM_SEG_NUMERIC   0x0006  ///< L6 数值方法
#define XM_SEG_SPECIAL   0x0007  ///< L7 特殊函数
#define XM_SEG_STATS     0x0008  ///< L8 随机数与统计
#define XM_SEG_AUTODIFF  0x0009  ///< L9 自动微分
#define XM_SEG_GEOMETRY  0x000A  ///< L10 计算几何
#define XM_SEG_PLATFORM  0x000B  ///< L11 数值平台与互操作
#define XM_SEG_VERIFY    0x0FFD  ///< 横切：可验证计算（球算术/区间算术）
#define XM_SEG_GPU       0x0FFE  ///< 横切：GPU 加速
#define XM_SEG_EXT       0x0FFF  ///< 扩展保留段（插件/行业域组件）

/// 整数窄化助手（C++ 下用 static_cast，避免旧式转换；C 下退回 C 风格转换）
/// @note 本仓编译选项开了 -Wold-style-cast，故公共宏内不得出现 C 风格强制转换
#ifdef __cplusplus
#define XM_STATUS_CAST(x) static_cast<int32_t>(x)
#else
#define XM_STATUS_CAST(x) ((int32_t)(x))
#endif

/// 组装错误码：高 16 位段号 + 低 16 位段内序号
/// 段内序号**只追加不复用**（见盒式头 R1）
#define XM_MAKE_STATUS(seg, no) \
    (XM_STATUS_CAST(((XM_STATUS_CAST(seg)) << 16) | (XM_STATUS_CAST(no) & 0xFFFF)))

/* ───────────────────────────────────────────────────────────────────────────
 * 通用错误码（Core 段）
 * 段内序号 1..10 已占用；下一个可用序号为 11。
 * ──────────────────────────────────────────────────────────────────────── */
#define XM_OK                (XM_STATUS_CAST(0))  ///< 成功（唯一为 0 的码）
#define XM_BAD_PARAM         XM_MAKE_STATUS(XM_SEG_CORE, 1)   ///< 参数非法（含空指针/越界/NaN 入参）
#define XM_OOM               XM_MAKE_STATUS(XM_SEG_CORE, 2)   ///< 内存不足或超出 Arena 配额（库状态不可信）
#define XM_NOT_IMPLEMENTED   XM_MAKE_STATUS(XM_SEG_CORE, 3)   ///< 未实现（骨架期统一用它；MILD 级）
#define XM_OVERFLOW          XM_MAKE_STATUS(XM_SEG_CORE, 4)   ///< 容量不足（两段式：必须写需求数）
#define XM_DOMAIN            XM_MAKE_STATUS(XM_SEG_CORE, 5)   ///< 值域外（如 gamma 在非正整数处）
#define XM_CONVERGENCE       XM_MAKE_STATUS(XM_SEG_CORE, 6)   ///< 迭代未收敛（牛顿/投影/求解器）
#define XM_PRECISION         XM_MAKE_STATUS(XM_SEG_CORE, 7)   ///< 精度不足或不可判定（要求更严的认证）
#define XM_NUMERIC           XM_MAKE_STATUS(XM_SEG_CORE, 8)   ///< 数值失效（运算中产生的 NaN/Inf 传播）
#define XM_UNSUPPORTED       XM_MAKE_STATUS(XM_SEG_CORE, 9)   ///< 该能力在本构型未编译进来（后端缺失）
#define XM_INVALID_STATE     XM_MAKE_STATUS(XM_SEG_CORE, 10)  ///< 状态非法（前置条件不满足/对象已失效）

/// 成功判定宏：只有 0 才是成功
/// 刻意**不**采用"低 16 位为 0 即成功"的宽松判定：本库的段内序号 0 不表示成功，
/// 宽松判定会让"某个段的成功码"被误判为成功，把错误吞掉
#define XM_SUCCEEDED(st) ((st) == XM_OK)

/**
 * @brief 取错误码所属模块段（高 16 位）。[STABLE]
 * @param[in] st 错误码。
 * @return 模块段常量（XM_SEG_* 之一；未登记段返回其高 16 位原值）。
 * @note 纯位运算，无查表；诊断层据此把错误路由到对应模块的诊断回调。
 * @see XmStatus_Number()
 */
int32_t XmStatus_Segment(XmStatus st);

/**
 * @brief 取错误码段内序号（低 16 位）。[STABLE]
 * @param[in] st 错误码。
 * @return 段内序号（0 表示成功；其余为段内唯一序号，永不复用）。
 * @note 序号在同一段内单调递增且永不复用（新增错误只能追加）。
 * @see XmStatus_Segment()
 */
int32_t XmStatus_Number(XmStatus st);

/**
 * @brief 查询错误码严重级。[STABLE]
 * @param[in] st 错误码。
 * @return XmSeverity 严重级。
 * @retval XM_SEV_NONE    st == XM_OK。
 * @retval XM_SEV_MILD    可忽略的降级或调用方可自行补救（未实现/后端缺失/容量不足）。
 * @retval XM_SEV_SERIOUS 真实失败但库状态完好；未登记的错误码亦归此档。
 * @retval XM_SEV_FATAL   库状态不可信（当前仅 XM_OOM）。
 * @warning fatal 级意味着库状态不可信，调用方必须重新初始化后再用。
 * @see XmSeverity
 */
XmSeverity XmStatus_Severity(XmStatus st);

/**
 * @brief 错误码稳定文本（供日志与诊断展示）。[STABLE]
 * @param[in] st 错误码。
 * @return 静态字符串指针，调用方禁止释放。
 * @retval 未登记的错误码 → 返回 `XM_UNKNOWN` 哨兵文本（**该串是字面量、不是符号**）。
 * @note 文本不作为控制流依据（不解析字符串判错），仅供展示与日志。
 * @note 诊断路径上不得再失败：本函数恒非 NULL。
 * @see XmStatus_Severity()
 */
const char* XmStatus_Text(XmStatus st);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_CORE_STATUS_H */
