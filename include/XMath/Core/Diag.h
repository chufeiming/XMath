/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Diag.h
 *  模块:   core（L0 底座） / diag（诊断与断言）
 *  职责:   不变式断言、错误传播宏与结构化诊断出口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R7 断言在 Release 下保留**：XM_CHECK 校验的是数据不变式（如"迭代区间
 *      收缩到零宽"），这类断言失败意味着计算状态已损坏，静默继续的代价远大于
 *      开销；性能敏感路径另有 XM_CHECK_DBG 变体（仅 Debug 生效）。
 *
 *      **R8 诊断参数一律结构化，禁 C 风格变参（...）**：变参调用在 x86-64 SysV
 *      与 Windows x64 上的调用约定不同，且 `printf` 家族无法表达"结构化字段"；
 *      本库要让诊断记录可被程序消费（而非只给人看），故处理器收到的是
 *      **记录结构体指针**，字段语义固定、可被上层序列化。
 *
 *      **R9 诊断出口只有一处可变状态，且不是文件作用域全局**：处理器注册表与
 *      "最近一次上报快照"是诊断系统**不可回避**的进程级/线程级状态，故全部收口
 *      在本模块内、用**函数内 static**（非文件作用域静态全局）承载；库内其它模块
 *      一律不得自建全局可变状态。需要跨线程看历史，走处理器回调而不是读全局。
 *
 *      **R10 错误传播用宏而非异常**：本库禁异常（跨 C ABI 边界抛出会是未定义行为），
 *      XM_PROPAGATE 把"三行 if-return"收敛为一行，既保留错误码语义，又杜绝
 *      "忘记检查返回值"这类最常见的内核缺陷。
 *------------------------------------------------------------------------------
 *  依赖:   core/status
 *  导出:   XmCheckLevel、XmDiagRecord、XmDiagHandler、XmDiag_SetHandler、
 *          XmDiag_AskCheckLevel、XmDiag_SetCheckLevel、XmDiag_AskLast、
 *          XmDiag_ClearLast、XmDiag_Report、XM_CHECK、XM_CHECK_DBG、XM_PROPAGATE
 *  不变量: 断言失败时上报的严重级恒为 XM_SEV_SERIOUS（除非断言码本身是 FATAL）；
 *          XmDiag_AskLast 的快照仅在触发线程内有效
 *  线程:   ctx-confined（处理器回调由宿主保证线程安全）；最近快照为 thread-local
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/
#ifndef XMATH_CORE_DIAG_H
#define XMATH_CORE_DIAG_H

#include <stdbool.h>
#include <stdint.h>

#include "XMath/Core/Status.h"

#ifdef __cplusplus
extern "C" {
#endif

/// 校验等级（自检强度三档） [STABLE]
typedef enum XmCheckLevel {
    XM_CHECK_OFF      = 0,  ///< 关闭额外自检：仅用于受控热路径，数据损坏不会被发现
    XM_CHECK_STANDARD = 1,  ///< 标准档：参数校验 + 基本不变式（生产推荐）
    XM_CHECK_FULL     = 2   ///< 全量档：附加一致性校验（慢，开发/CI 默认）
} XmCheckLevel;

/// 最近一次诊断上报快照 [STABLE]
/// 指针字段指向线程本地静态存储，调用方禁止释放、禁止跨线程持有
typedef struct XmDiagRecord {
    XmStatus   st;    ///< 错误码
    XmSeverity sev;   ///< 严重级
    const char* file; ///< 源文件（__FILE__；可空）
    int32_t    line;  ///< 行号
    const char* msg;  ///< 断言条件文本（可空）
} XmDiagRecord;

/// 诊断回调类型（结构化参数，禁 C 风格变参）
/// 参数依次为：记录快照、用户上下文
typedef void (*XmDiagHandler)(const XmDiagRecord* rec, void* user);

/**
 * @brief 注册诊断处理器（断言/错误上报出口）。[STABLE]
 * @param[in] fn   处理器；NULL 表示不处理（库默认不写 stdout/stderr）。
 * @param[in] user 透传上下文。
 * @return 原有处理器，便于链式包装（先存旧值再恢复）。
 * @note 库不擅自打印：宿主可能运行在无控制台环境，诊断出口一律由上层决定。
 * @warning 处理器须由宿主保证线程安全（库可能在多线程触发诊断）。
 * @see XmDiagHandler
 */
XmDiagHandler XmDiag_SetHandler(XmDiagHandler fn, void* user);

/**
 * @brief 设置自检强度档位。[STABLE]
 * @param[in] level 校验档位。
 * @note 默认 XM_CHECK_FULL（开发期全量自检）；生产环境由宿主显式降档换性能。
 * @warning XM_CHECK_OFF 档下库不再做额外自检，数据损坏不会被发现——仅在受控热路径使用。
 * @see XmDiag_AskCheckLevel()
 */
void XmDiag_SetCheckLevel(XmCheckLevel level);

/**
 * @brief 查询当前自检强度档位。[STABLE]
 * @return XmCheckLevel 当前档位。
 * @see XmDiag_SetCheckLevel()
 */
XmCheckLevel XmDiag_AskCheckLevel(void);

/**
 * @brief 查询本线程最近一次诊断上报快照。[STABLE]
 * @param[out] out 记录快照（指针字段指向 thread-local 静态存储）。
 * @return true 表示存在未清除的上报。
 * @note 供宿主日志与上层轮询（错误出口不止返回码一条路径）；跨线程请走处理器回调。
 * @see XmDiag_ClearLast()
 */
bool XmDiag_AskLast(XmDiagRecord* out);

/**
 * @brief 清除本线程最近上报快照。[STABLE]
 * @note 与 XmDiag_AskLast 配对：宿主消费完快照后清除，避免把旧错误当新错误。
 * @see XmDiag_AskLast()
 */
void XmDiag_ClearLast(void);

/**
 * @brief 统一断言上报点（内部用，勿直接调用）。[INTERNAL]
 * @param[in] st   断言失败对应的错误码。
 * @param[in] file 源文件路径（__FILE__）。
 * @param[in] line 行号（__LINE__）。
 * @param[in] msg  断言文本（通常为字符串化的条件）。
 * @note 由 XM_CHECK 宏调用；无处理器时除记录最近快照外无其它副作用。
 * @see XM_CHECK()
 */
void XmDiag_Report(XmStatus st, const char* file, int32_t line, const char* msg);

#ifdef __cplusplus
} /* extern "C" */
#endif

/* --- 宏（C/C++ 通用） --- */

/// 不变式断言：cond 为假则上报并返回 code（**Release 下保留**）
/// 用法：XM_CHECK(n > 0, XM_INVALID_STATE);
/// @note 仅可用于返回 XmStatus 的函数（宏内含 return）。
#define XM_CHECK(cond, code)                                          \
    do {                                                              \
        if (!(cond)) {                                                \
            XmDiag_Report((code), __FILE__, __LINE__, #cond);         \
            return (code);                                            \
        }                                                             \
    } while (0)

/// 仅 Debug 生效的断言（Release 下编译期消失，用于高频热路径的冗余校验）
#ifndef NDEBUG
#define XM_CHECK_DBG(cond, code) XM_CHECK(cond, code)
#else
#define XM_CHECK_DBG(cond, code) ((void)0)
#endif

/// 错误传播：非成功即原样返回（消灭"忘记检查返回值"这类内核缺陷）
/// 用法：XM_PROPAGATE(XmArena_Alloc(arena, n, &p));
#define XM_PROPAGATE(st)                             \
    do {                                             \
        XmStatus _xm_st_ = (st);                     \
        if (!XM_SUCCEEDED(_xm_st_)) { return _xm_st_; } \
    } while (0)

#endif /* XMATH_CORE_DIAG_H */
