/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Thread.h
 *  模块:   core（L0 底座） / thread（并行模式与线程私有暂存）
 *  职责:   并行策略、可用并发度查询、线程私有暂存上下文与数据并行遍历契约
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R19 并行粒度必须显式暴露**：只做内部自动并行会丧失可预测性——调用方
 *      无法判断某次调用是否可安全并发。故本库把"策略"（是否允许并行）与"执行"
 *      （本次遍历怎么跑）分开暴露，且**策略可查**：任何时刻调用方都能问出当前
 *      模式，而不是"猜"。
 *
 *      **R20 求值器绝不跨线程共享**：共享可变计算器是数据竞争的经典来源。
 *      正确做法是"每线程一份计算器 + 原型去重"，XmThreadCtx 就是这类线程私有
 *      暂存的安放处，使算法不必把缓存藏在全局静态里。
 *
 *      **R21 ctx 与数据所有权正交**：ctx 是线程维的暂存（随线程销毁），与调用方
 *      的数据缓冲区无关。销毁 ctx 不影响任何数据缓冲区的有效性；二者不得混谈。
 *
 *      **诚实登记（当前实现边界）**：XmParallel_For 目前**串行执行**——语义与
 *      并行一致（半开区间、不重不漏、遇错即停并保留首个错误码），只是不并行。
 *      之所以**不**返回 XM_NOT_IMPLEMENTED：串行执行本身就是完整且正确的语义，
 *      谎称"未实现"会让调用方跳过本可用的路径。未来并行调度器落地后，本函数的
 *      外部语义不变，**只在结果完成顺序上变得更不可预测**。
 *------------------------------------------------------------------------------
 *  依赖:   core/status
 *  导出:   XmParallelMode、XmParallelFn、XmThreadCtx、XmParallel_SetMode、
 *          XmParallel_AskMode、XmParallel_AskThreads、XmThread_CreateCtx、
 *          XmThread_DestroyCtx、XmThread_AskCtx、XmParallel_For
 *  不变量: mode ∈ {OFF, ON_DEMAND, ALWAYS}；XmParallel_AskThreads() >= 1；
 *          XmThreadCtx 非空 ⇒ 仅创建者线程可见；XmParallel_For 的 [begin,end)
 *          半开区间不重叠、不遗漏
 *  线程:   thread-safe（SetMode 为进程级写，须在无并发作业时调用）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L0-T1：L0 Core 契约底座）
 *============================================================================*/
#ifndef XMATH_CORE_THREAD_H
#define XMATH_CORE_THREAD_H

#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 并行策略（进程级策略；查询接口恒可答，避免调用方靠猜） [STABLE]
typedef enum XmParallelMode {
    XM_PARALLEL_OFF       = 0,  ///< 完全串行（确定性优先、调试用；默认值）
    XM_PARALLEL_ON_DEMAND = 1,  ///< 仅显式请求并行的算子启用
    XM_PARALLEL_ALWAYS    = 2   ///< 允许库自行选择并行路径（吞吐优先）
} XmParallelMode;

/// 线程私有暂存上下文（不透明；不持有任何数据所有权）
typedef struct XmThreadCtxS* XmThreadCtx;

/// 数据并行体：处理 [index] 一项；返回非 XM_OK 即中止整批（保留首个错误码）
typedef XmStatus (*XmParallelFn)(int64_t index, void* user);

/**
 * @brief 设置并行策略（进程级）。[STABLE]
 * @param[in] mode 目标策略。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM mode 不在枚举范围内。
 * @note 影响所有"可并行算子"的调度选择；不改变任何算子的结果语义。
 * @warning 存在并发作业时切换策略属未定义行为——先排空作业再切换。
 * @see XmParallel_AskMode()
 */
XmStatus XmParallel_SetMode(XmParallelMode mode);

/**
 * @brief 查询当前并行策略。[STABLE]
 * @return XmParallelMode 当前策略（默认为 XM_PARALLEL_OFF）。
 * @note 纯读，无副作用；可在任意线程调用。
 * @see XmParallel_SetMode()
 */
XmParallelMode XmParallel_AskMode(void);

/**
 * @brief 查询本机可用并发度（硬件并发度，至少为 1）。[STABLE]
 * @return int32_t 线程数（>= 1）。
 * @note 返回值是**硬件能力提示**，不是本库当前的并行度承诺：当前
 *       XmParallel_For 为串行执行（见盒式头诚实登记），实际并发度恒为 1。
 * @see XmParallelMode
 */
int32_t XmParallel_AskThreads(void);

/**
 * @brief 为当前线程创建私有暂存上下文。[STABLE]
 * @param[out] out 上下文句柄（失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @retval XM_OOM      无法分配暂存。
 * @note 每线程建议只创建一个并复用；重复创建只增加暂存开销，不产生竞态。
 * @warning 该上下文只对创建线程有效，禁止跨线程传递。
 * @see XmThread_DestroyCtx()
 */
XmStatus XmThread_CreateCtx(XmThreadCtx* out);

/**
 * @brief 销毁线程私有上下文并释放其暂存。[STABLE]
 * @param[in] ctx 上下文句柄（NULL 视为无操作）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM ctx 非本线程创建。
 * @note 只释放算法暂存（求值缓存、离散缓冲等），不影响任何数据缓冲区。
 * @see XmThread_CreateCtx()
 */
XmStatus XmThread_DestroyCtx(XmThreadCtx ctx);

/**
 * @brief 取当前线程的上下文（未创建则返回 NULL）。[STABLE]
 * @return XmThreadCtx 当前线程上下文；未创建返回 NULL。
 * @note 供算法内部取暂存用；调用方不得缓存该指针跨线程使用。
 * @see XmThread_CreateCtx()
 */
XmThreadCtx XmThread_AskCtx(void);

/**
 * @brief 数据并行遍历：对 [begin,end) 逐项调用 fn。[STABLE]
 * @param[in] begin 起始下标（含）。
 * @param[in] end   终止下标（不含）。
 * @param[in] fn    处理体（不可为空）。
 * @param[in] user  透传给 fn 的用户数据（可空）。
 * @return XmStatus 全部成功返回 XM_OK；否则返回首个非 XM_OK（并中止剩余）。
 * @retval XM_BAD_PARAM fn 为空或 end < begin。
 * @note 每项之间**必须无数据依赖**：区间不重叠、不遗漏，完成顺序在并行模式下
 *       不可预测（当前实现为串行，完成顺序确定）。
 * @warning fn 内部不得并发修改同一份可变数据——写入须串行化。
 * @see XmParallelMode
 */
XmStatus XmParallel_For(int64_t begin, int64_t end, XmParallelFn fn, void* user);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_CORE_THREAD_H */
