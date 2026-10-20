/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BackendLapack.cpp
 *  模块:   linalg（L3 稠密线性代数） / backend（后端状态）
 *  职责:   后端查询（当前走哪条路径）+ 外部稠密后端的编译期分支（唯一允许出现
 *          后端库名的源文件）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 公共头零后端命中**：后端库名只允许出现在本文件，且全部在编译期守卫
 *      内（07 篇 §6 验收锚点 27/28：公共头命中数 0；本层的源文件里只有本文件
 *      命中，且命中必须在守卫内）。
 *
 *      **R2 语义不随后端变化**：03 篇 §7 的硬纪律是"后端缺失不得改变语义，只允许
 *      改变性能与误差界的保守度"。本层的内置实现是 XMath **自研的最小闭包**
 *      （07 篇 §1.2 原则 1、§4.9），不是成熟库的复刻；本文件让调用方能**问出**
 *      本构建实际走哪条路径，而不是靠猜。
 *
 *      **R3 后端查询不得虚报**：查询的语义是分解**实际走的路径**（头文件不变量）。
 *          外部稠密后端的**适配尚未落地** ⇒ 即使构建打开了外部后端选项，分解仍走
 *          内置闭包 ⇒ 查询必须如实返回 BUILTIN。虚报外部后端会让调用方误以为误差界
 *          的保守度由外部实现保证（03 篇 §7 的诚实性要求），本层拒绝这种冒充。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/backend
 *  导出:   XmLinalg_CurrentBackend、XmLinalg_BackendQuery
 *  不变量: XmLinalg_CurrentBackend 恒返回本构建实际使用的后端；
 *          外部后端未编入时恒为 XM_LINALG_BACKEND_BUILTIN；
 *          外部适配落地前亦恒为 XM_LINALG_BACKEND_BUILTIN（不虚报）
 *  线程:   immutable
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *      2026-10-20  rev2  后端查询改为按**实际路径**报告：外部适配未落地时不再
 *                      虚报 EXTERNAL（07 篇 §6 锚点 24/25 的跨构型比对以该口径
 *                      为前提）
 *============================================================================*/

#include "XMath/Linalg/Backend.h"

#include "XMath/Linalg/Status.h"

#if XM_HAVE_LAPACK
/* 外部稠密后端分支：仅在编译期能力宏打开时生效。
 * 语义纪律（03 篇 §7）：后端缺失不得改变语义，只允许改变性能与误差界的保守度；
 * 且误差界口径必须与内置路径同口径（07 篇 §4.9 的最后一行）。 */
namespace {
/* NOTE(name): 外部后端的对接尚未落地（内置最小闭包先行）。
 * 落地时必须保证：① 同一输入下两种构型的结果**逐位相同**或差异有据；
 * ② 误差界口径不宽于内置路径；③ 分解入口切到外部例程后，查询按**实际路径**
 * 返回 EXTERNAL。本标志位恒假 ⇒ 查询不会虚报外部后端（见 R3）。 */
const bool kExternalDecompositionImplemented = false;
} /* namespace */
#endif /* XM_HAVE_LAPACK */

XmLinalgBackend XmLinalg_CurrentBackend(void)
{
#if XM_HAVE_LAPACK
    /* 外部适配未落地 ⇒ 分解仍走内置闭包 ⇒ 如实报告 BUILTIN（见 R3）。 */
    if (kExternalDecompositionImplemented) {
        return XM_LINALG_BACKEND_EXTERNAL;
    }
#else
    /* 未编入外部后端 ⇒ 只有内置路径。 */
#endif
    return XM_LINALG_BACKEND_BUILTIN;
}

XmStatus XmLinalg_BackendQuery(XmLinalgBackend* backend, int64_t* maxDim)
{
    if (backend != nullptr) {
        *backend = XmLinalg_CurrentBackend();
    }
    if (maxDim != nullptr) {
        *maxDim = XM_LINALG_MAX_DIM_F64;
    }
    return XM_OK;
}
