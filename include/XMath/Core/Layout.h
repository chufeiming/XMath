/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Layout.h
 *  模块:   core（L0 底座） / layout（存储序重排原语）
 *  职责:   行主序 ↔ 列主序的位精确内存重排原语（纯搬运，不含任何数学运算）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 原语归 L0-Core（15 篇 §1.3 的归属裁定）**：L3 的 LAPACK 后端要吃
 *      **列主序**数据，若把重排原语放在 L11，L3 就得依赖 L11 ⇒ 构成 24 篇 §4
 *      明文禁止的**向上依赖** ⇒ 原语必须比 L11 更低，落 L0-Core。L11 只保留
 *      平台侧封装（外部缓冲区交入与视图构造），本头是它的**下游**依赖。
 *
 *      **R2 只搬元素、不做数学**（24 篇 §2 的分层纪律）：搬运是**位精确**的
 *      （逐元素复制，无算术、无舍入）⇒ 目标与源**逐位相同**，误差恒为 0。
 *      故 typed 入口的 `err` 恒填 `{abs = 0, rel = 0}`——这是**如实声明"精确"**
 *      （03 篇 §3.1：两者皆 0 即"可判定为精确"），**不是**"省略误差界"。
 *
 *      **R3 全仓只有一份重排实现**（00 篇 §3.2 的单一实现点原则 / D-13）：
 *      重排内核按**元素宽度模板化**（typed 档与字节档共用同一套下标算术），
 *      L11 的 `Interop.cpp` 改为向下调用本头 ⇒ 仓内不出现第二份重排循环。
 *      两份实现必然各自漂移：带隙处理与跨度校验的口径一旦分叉，同一份输入在
 *      两条路径上会得到**静默不同**的结果（这类分叉不报错，只会算错）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status（XmStatus 与错误码）、core/precision（XmErrBound）
 *  导出:   XmCore_CopyColumnMajorToRowMajor、XmCore_CopyRowMajorToColumnMajor、
 *          XmCore_CopyColumnMajorToRowMajorBytes
 *  不变量: 成功路径恒写全出参（含 err 的 {0, 0}）；失败路径一律不写出参；
 *          列主序元素的源下标恒为 c*lda+r；行主序元素的目标下标恒为 r*cols+c；
 *          列主序侧的跨度下界恒为 `lda >= rows`（相邻列不得重叠）；
 *          搬运后目标元素与源元素**逐位相同**
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W15：L0-Core 落地布局重排原语；L11 改为向下调用）
 *      2026-10-25  rev2  **补写 `XmCore_CopyColumnMajorToRowMajorBytes` 的取级理由**
 *                      （23 篇 §3 五件套第 2 件「稳定级」）：该入口的 `@note` 新增一段
 *                      ① **当前为何不能冻结**（**元素宽度域尚未裁定**：公共头只写
 *                      `elemBytes >= 1`，而唯一的仓内消费方传的是 `XmDType` 的元素
 *                      宽度；且 "dtype ⇄ 宽度" 对应表是 15 篇 §7.2 第 8 行**显式登记
 *                      为仍在动的对象**）、② **冻结条件**（宽度域与对应规则裁定定稿
 *                      **且** 参数集合与语义在裁定落地后的那一次 ABI 基线重生成中
 *                      保持不变 ⇒ 随该次重生成改标 `[STABLE]`）⇒ **只改注释 ⇒
 *                      公共 API 签名与 ABI 零漂移**。
 *      2026-10-25  rev3  **列主序侧的跨度下界由「不小于 `cols`」收紧为「不小于
 *                      `rows`」**（26 篇 **A-199** 的落地；同族缺陷 **A-198**）：
 *                      旧口径允许「`cols` ≤ `lda` < `rows`」⇒ 相邻两列**重叠**
 *                      （元素 (r,c) 与 (r,c+1) 指向同一处）⇒ 重排读到的是错位内存
 *                      ⇒ **静默算错**；且与本文件行主序侧的 `ldc` 下界「不小于
 *                      `rows`」**不对称** ⇒ 两侧统一为「**跨度 ≥ 该跨度方向上块的
 *                      自身长度**」（列主序的块 = 列，块长 = `rows`）。
 *                      ⇒ **可接受的输入集合收紧（行为变更）**：落在该区间的调用方
 *                      现在被判 `XM_BAD_PARAM` ⇒ ⇒ **仓外快照作废**（外部调用方按
 *                      旧口径写的调用点失效）⇒ 公共 API 签名与 ABI **零漂移**
 *                      （只改校验与注释）。
 *============================================================================*/
#ifndef XMATH_CORE_LAYOUT_H
#define XMATH_CORE_LAYOUT_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 列主序 → 行主序的**位精确**内存重排（f64 档）。[STABLE]
 * @param[in]  src  列主序源缓冲（基址）；元素 (r, c) 位于 `src[c * lda + r]`。
 * @param[in]  rows 行数；须 >= 1。
 * @param[in]  cols 列数；须 >= 1。
 * @param[in]  lda  列主序行跨度（相邻两列首元素的元素间隔）；须 >= rows。
 * @param[out] dst  行主序目标缓冲（基址）；元素 (r, c) 位于 `dst[r * cols + c]`；
 *                 须容纳 `rows * cols` 个元素。
 * @param[out] err  误差界（成功时恒被写入 `{0, 0}`；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / dst / err 为空；rows <= 0；cols <= 0；lda < rows；
 *         元素总数或缓冲字节规模溢出 int64。
 * @note **位精确搬运 ⇒ 误差恒为 0**：本操作只复制元素、不做任何算术（无舍入）
 *       ⇒ 目标缓冲与源**逐位相同**。故 `err` 恒为 `{abs = 0, rel = 0}`——
 *       这是**如实声明"精确"**，不是"省略误差界"（03 篇 §3.1）。
 * @note `lda > rows` 的**带隙**（列主序的行填充位）**不搬运**：目标缓冲是紧密
 *       的行主序，源里的填充位被丢弃——这正是"重排"的定义。
 * @note 目标缓冲是**紧密**的（行主序无空隙）；本入口不提供带隙的行主序目标。
 * @note **跨度下界为什么是 `rows` 而不是 `cols`**：`lda` 是**相邻两列首元素的元素
 *       间隔** ⇒ 若 `lda < rows`，列 c 的末元素会落进列 c+1 的首元素区间 ⇒
 *       **相邻列重叠** ⇒ 重排读到的不是矩阵而是错位的内存（**静默算错**，不报错）
 *       ⇒ 契约取「**跨度 ≥ 该跨度方向上块的自身长度**」（列主序的块 = 列，块长 =
 *       `rows`）⇒ 与行主序侧目标跨度的 `ldc` 下界**对称**（26 篇 A-199）。
 * @warning 调用方义务：源缓冲须至少容纳 `(cols - 1) * lda + rows` 个元素、目标
 *          缓冲须至少容纳 `rows * cols` 个元素；本层**无法**校验真实容量。
 * @see XmCore_CopyRowMajorToColumnMajor()
 * @see XmCore_CopyColumnMajorToRowMajorBytes()
 */
XmStatus XmCore_CopyColumnMajorToRowMajor(const double* src, int64_t rows, int64_t cols, int64_t lda,
                                           double* dst, XmErrBound* err);

/**
 * @brief 行主序 → 列主序的**位精确**内存重排（f64 档）。[STABLE]
 * @param[in]  src  行主序源缓冲（基址，紧密）；元素 (r, c) 位于 `src[r * cols + c]`。
 * @param[in]  rows 行数；须 >= 1。
 * @param[in]  cols 列数；须 >= 1。
 * @param[in]  ldc  目标列主序的行跨度（相邻两列首元素的元素间隔）；须 >= rows。
 * @param[out] dst  列主序目标缓冲（基址）；元素 (r, c) 位于 `dst[c * ldc + r]`。
 * @param[out] err  误差界（成功时恒被写入 `{0, 0}`；失败时不写）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / dst / err 为空；rows <= 0；cols <= 0；ldc < rows；
 *         元素总数或缓冲字节规模溢出 int64。
 * @note 与 `XmCore_CopyColumnMajorToRowMajor()` 互为逆运算：**往返一次**后目标
 *       与源**逐位相同**（本头不做任何舍入，往返不损失精度）。
 * @note 目标列主序缓冲的**带隙**（`ldc > rows` 的行填充位）**不写入**：填充位的
 *       内容未定义（本入口只写矩阵元素，不清零填充位）。
 * @warning 调用方义务：源缓冲须至少容纳 `rows * cols` 个元素、目标缓冲须至少
 *          容纳 `(cols - 1) * ldc + rows` 个元素；本层**无法**校验真实容量。
 * @see XmCore_CopyColumnMajorToRowMajor()
 */
XmStatus XmCore_CopyRowMajorToColumnMajor(const double* src, int64_t rows, int64_t cols, int64_t ldc,
                                           double* dst, XmErrBound* err);

/**
 * @brief 列主序 → 行主序的**位精确**内存重排（**元素宽度泛型**）。[EVOLVING]
 * @param[in]  src      列主序源缓冲（基址）；元素 (r, c) 位于 `src[c * lda + r]`。
 * @param[in]  rows     行数；须 >= 1。
 * @param[in]  cols     列数；须 >= 1。
 * @param[in]  lda      列主序行跨度；须 >= rows。
 * @param[in]  elemBytes 单个元素的字节宽度；须 >= 1。
 * @param[out] dst      行主序目标缓冲（基址）；须容纳 `rows * cols * elemBytes` 字节。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM src / dst 为空；rows <= 0；cols <= 0；lda < rows；
 *         elemBytes <= 0；字节数或元素下标溢出 int64。
 * @note **为什么要有宽度泛型入口**：L11 的外部缓冲区交入支持多种 dtype
 *       （F32 / F64 / I32 / I64 / BOOL），而**精度档**由本头的 typed 入口承载
 *       ⇒ 宽度泛型入口让 L11 与本头**共用同一份重排内核**（15 篇 §1.3 的
 *       "单一实现点"），仓内不出现第二份重排循环。
 * @note 本入口**不产出数值结果**（只搬运不透明字节）⇒ **不带** `XmErrBound`
 *       出参：无值出参即无误差界；搬运位精确，误差恒为 0（03 篇 §3.3）。
 * @note **稳定级取 `[EVOLVING]` 的理由**（23 篇 §3 五件套第 2 件「稳定级」）：
 *       ① **当前为何不能冻结**——本入口的**元素宽度域尚未裁定**：公共头当前只写
 *       `elemBytes >= 1`（任意字节宽皆可），而**唯一的仓内消费方**（L11 的
 *       `XmPlatform_ViewFromColumnMajor`）传入的是 `XmDType` 的**元素宽度**
 *       （当前受支持的 dtype 集合为 F32 / F64 / I32 / I64 / BOOL）⇒ "本入口是
 *       **任意字节宽**的通用搬运" 还是 "**元素类型宽度**的搬运" 这条**入参契约**
 *       尚未裁定；且 "dtype ⇄ 宽度" 的对应表本身是**显式登记为仍在动的对象**
 *       （15 篇 §7.2 第 8 行：`XmDType` 于 2026-10-23 追加了哨兵取值并明文
 *       「受支持的 dtype 集合仍是 5 个」）⇒ 冻结即冻结住一条还会变的入参契约；
 *       ② **冻结条件**——**元素宽度域**与 **dtype ⇄ 宽度对应规则**裁定定稿
 *       （无论结论是"任意字节宽"还是别的表述）**且** 本入口的参数集合与语义在
 *       **裁定落地后的那一次 ABI 基线重生成**中保持不变（即裁定未要求改签名）
 *       ⇒ 随**负责人统一重生成 ABI 基线**再改标 `[STABLE]`。
 * @warning 调用方义务：源缓冲须至少容纳 `((cols - 1) * lda + rows) * elemBytes`
 *          字节、目标缓冲须至少容纳 `rows * cols * elemBytes` 字节。
 * @see XmCore_CopyColumnMajorToRowMajor()
 */
XmStatus XmCore_CopyColumnMajorToRowMajorBytes(const void* src, int64_t rows, int64_t cols, int64_t lda,
                                                int64_t elemBytes, void* dst);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_CORE_LAYOUT_H */
