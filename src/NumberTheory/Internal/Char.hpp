/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Char.hpp
 *  模块:   numtheory（L1 数论·多项式·有限域） / internal（层内私有表示）
 *  职责:   实 Dirichlet 特征的**层内表示**与取值原语（公共面只见不透明句柄）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 公共面只见不透明句柄**：公共头的 `XmDirichletChar` 是
 *      `struct XmDirichletCharOpaque*` ⇒ 布局私有（00 篇 §6.2「公共 ABI 面不含
 *      任何布局」）⇒ 本头是**私有头**，只能被 `src/NumberTheory/` 内部与**白盒
 *      测试**引用。
 *
 *      **R2 表与句柄**共用**一次分配**：句柄（含 4 个标量）与取值表**同块**申请
 *      （表紧跟在句柄之后）⇒ 释放只需一次 `XmMem_Free` ⇒ 不存在「句柄释放了但
 *      表还在」的中间态；元素是平凡可复制的 `int32_t`（禁 placement new ⇒ 裸块里
 *      只能放 POD，22 篇 §4 的 L004）。
 *
 *      **R3 取值规则只有一份实现**：χ(n) 的取值依赖「表长 ≤ 模数」与「周期
 *      延拓」两条 ⇒ 写成**内联原语**放在本头 ⇒ 三个实现 TU（构造 / 卷积 /
 *      广义 Bernoulli）**共用同一份** ⇒ 不会出现「两处各算一遍、结果漂移」。
 *
 *      **R4 `real` 标志是「复字符 ⇒ XM_UNSUPPORTED」这条契约的唯一落点**：公共
 *      构造入口只接受 {0,+1,-1} 的取值 ⇒ 经公共面**造不出**复字符；但闭式值入口
 *      仍必须对复字符给出 `XM_UNSUPPORTED`（而不是悄悄给一个错值）⇒ 保留一个
 *      **内部**构造入口（`XmI_CharNewRaw`）可造出复字符，供白盒测试与将来的
 *      复字符落地复用。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/mem、numtheory/numtheory（公共头）
 *  导出:   XmDirichletCharOpaque（**全局作用域**，公共不透明标签的补全）与
 *          xm::numtheory 命名空间内的 XmI_Char* 原语
 *  不变量: ① 句柄的 count ≤ conductor 且 conductor ≥ 1；
 *          ② 取值表恒指向同块分配的尾部（长度 = count）；
 *          ③ 取值原语对任意整数 n 返回确定的 int32_t；
 *          ④ 失败路径不改写任何出参
 *  线程:   confined（句柄由调用方独占；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev1  初版（L1 数论第三批切片：Dirichlet 特征的层内表示）
 *============================================================================*/
#ifndef XMATH_NUMBERTHEORY_INTERNAL_CHAR_H
#define XMATH_NUMBERTHEORY_INTERNAL_CHAR_H

#include <cstdint>

#include "XMath/Core/Mem.h"
#include "XMath/Core/Status.h"
#include "XMath/NumberTheory/NumTheory.h"

/// 实 Dirichlet 特征的层内表示（**公共不透明标签的补全**；布局私有）
/// @note ⚠ 本结构体**必须**在**全局作用域**定义：公共头写的是
///       `typedef struct XmDirichletCharOpaque* XmDirichletChar;` ⇒ 该标签由
///       typedef 引入**全局**作用域（C++ 的 elaborated-type-specifier 规则）
///       ⇒ 若把它放进 `xm::numtheory`，公共句柄与内部表示就成了**两个不同的类型**
///       ⇒ 编译期就会炸（实测踩过）。
/// @note 句柄与取值表**同块分配**（见盒式头 R2）⇒ `values` 指向本结构体之后。
struct XmDirichletCharOpaque {
    uint32_t conductor; ///< 模 f（≥ 1）
    uint32_t count;     ///< 取值表长度（≤ conductor）
    int32_t real;       ///< 1 = 实字符；0 = 复字符（仅内部构造路径可达，见 R4）
    int32_t* values;    ///< 取值表（长度 = count；values[i] = χ(i+1)）
};

namespace xm {
namespace numtheory {

/// 取值下标：idx = ((n - 1) mod f)，落在 [0, f)
/// @param[in] f 模数（须 ≥ 1）
/// @param[in] n 自变量（任意 int64）
/// @return 下标（uint32；f ≤ 2^32-1 ⇒ 结果恒可容纳）
/// @note 写成「先取 n mod f 再回退一格」⇒ **不**做 n-1 的算术 ⇒ n = INT64_MIN
///       也不溢出（未定义行为）。
inline uint32_t XmI_CharIndex(uint32_t f, int64_t n)
{
    int64_t r = n % static_cast<int64_t>(f);
    if (r < 0) {
        r += static_cast<int64_t>(f);
    }
    const int64_t idx = (r == 0) ? (static_cast<int64_t>(f) - 1) : (r - 1);
    return static_cast<uint32_t>(idx);
}

/// 取 χ(n)（层内原语；表长不足时按 0 处理）
/// @param[in] c 字符（层内表示）
/// @param[in] n 自变量（任意 int64）
/// @return χ(n)（int32_t）
inline int32_t XmI_CharValueAt(const XmDirichletCharOpaque* c, int64_t n)
{
    const uint32_t idx = XmI_CharIndex(c->conductor, n);
    if (idx >= c->count) {
        return 0;
    }
    return c->values[idx];
}

/// 内部构造入口（**可造出复字符**；公共面不暴露）
/// @param[in]  conductor 模数 f（须 ≥ 1）
/// @param[in]  values    取值表（长度 = count）
/// @param[in]  count     表长（须 ≥ 0 且 ≤ conductor）
/// @param[in]  real      1 = 实字符；0 = 复字符
/// @param[out] out       新建句柄（失败时不写）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_BAD_PARAM 参数非法（out 为空 / f 为 0 / count 越界 / 取值含非
///                       {0,+1,-1} 的值 —— 复字符的取值仍限 {0,+1,-1}，复字符性
///                       由 `real` 标志承载）。
/// @retval XM_OOM       内存分配失败。
/// @note **白盒用途**：公共构造入口拒绝 {0,+1,-1} 之外的取值 ⇒ 复字符**造不出**
///       ⇒ 闭式值入口的「复字符 ⇒ XM_UNSUPPORTED」分支在公共面上**不可达**
///       （如实登记为结构性不可达）⇒ 本入口是那条分支的**唯一**可达路径
///       （供白盒断言使用）。
XmStatus XmI_CharNewRaw(uint32_t conductor, const int32_t* values, int32_t count, int32_t real,
                        XmDirichletChar* out);

} /* namespace numtheory */
} /* namespace xm */

#endif /* XMATH_NUMBERTHEORY_INTERNAL_CHAR_H */
