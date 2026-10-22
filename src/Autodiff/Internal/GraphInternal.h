/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GraphInternal.h
 *  模块:   autodiff（L9 自动微分） / internal（图与注册表的内部布局）
 *  职责:   算子图与算子注册表的**私有布局**、内部查找、内存助手与求值守卫
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 不透明对象必须是 POD**：公共头把 `XmAdGraph` / `XmAdRegistry` 声明为
 *      不透明类型，其创建入口只能给出指针 ⇒ 实现侧必须自己分配内存。本仓禁裸
 *      `new`（01 篇 §5），而 placement new 被门禁 L004 明文判红 ⇒ **只能走
 *      `XmMem_Alloc` + 手工初始化成员**（与 L3 的 Workspace、Sparse 的 Matrix
 *      同一口径）。⇒ 与堆对象绑定的结构**一律不含构造函数**，增长数组用
 *      「裸指针 + 计数 + 容量」三字段手工管理。
 *
 *      **R2 动态内存只走三条合法处置**（28 篇 D-45）：本层曾把**标准库动态容器**
 *      当作"自动存储对象 ⇒ 不涉及堆分配"——**这是错的**：容器一旦增长
 *      就向堆申请，而本仓以 `-fno-exceptions` 构建（22 篇 §5）⇒ 分配失败走
 *      `std::terminate` ⇒ **进程终止**，不是 `XM_OOM`（25 篇 §3：分配失败必须被
 *      处理）。⇒ 本层**零标准库动态容器**：一切堆内存经 Core 的分配原语
 *      （`XmMem_Alloc` / `XmMem_Free`）申请并**显式判 NULL** ⇒ 失败返回
 *      `XM_OOM` 且**不写任何出参**（22 篇 §3.1）。
 *
 *      **R3 缓冲长度分两类：有界 vs 调用方决定**：① **可证上界** ⇒ 走栈上定长
 *      缓冲（`ScratchBuf`，栈容量 `kStackArgc = 8`，覆盖**全部有界元数**的算子
 *      ——最大元数 = `XM_AD_OP_HYPER` 的 6）⇒ **零堆分配 ⇒ 分配失败不可达**；
 *      ② **调用方决定**（节点数 / 输入数 / 变元元数）⇒ **无可证上界** ⇒ 只能
 *      走 ③（`AdBuf`：经 `XmMem_Alloc` 申请并判 NULL）。**为什么这样分**：变元
 *      元数算子 `XM_AD_OP_SUM` 的元数区间是 [1, -1]（公共头 Graph.h 明写），**不可
 *      用"加个上限"换有界**——那是砍掉公共契约已承诺的能力 ⇒ 只能让分配失败
 *      可报告。
 *
 *      **R4 图是纯数据**：节点只记「算子 + 入边偏移 + 常量值」，不含函数指针 ⇒
 *      图可序列化、可缓存、可跨进程传递（13 篇 §2.3）。规则（函数指针）只存在
 *      于注册表里，由图**按算子与档**查表取得。
 *
 *      **R5 伴随量按固定次序累加**：反向扫描顺序 = 节点编号的逆序 ⇒ 累加次序
 *      固定 ⇒ 同输入下梯度逐位相同（13 篇 §4.2 第 2 条）。
 *
 *      **R6 confined 守卫用原子引用**：图是 confined 对象（同一图不得被多线程
 *      并发求值）。守卫位是 POD 里的一个字节 ⇒ 用 `std::atomic_ref` 原子访问它
 *      （C++20）——既不需要把图变成非 POD，也不需要静态全局哨兵。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/mem、autodiff/graph、autodiff/registry
 *  导出:   XmAdGraphNode、XmAdRuleEntry（补全公共头的两个不透明类型）；
 *           xm::ad（内部 C++ 面；不承诺 ABI）
 *  不变量: ① 节点数组只增不改 ⇒ 节点编号序即拓扑序；
 *          ② 注册表内同一「算子 × 档」至多一条规则；
 *          ③ 失败时不写出参（22 篇 §3.1）；
 *          ④ 堆分配失败 ⇒ 返回 XM_OOM，**不**进程终止（25 篇 §3）
 *  线程:   图与注册表实例均为 confined（一实例一线程）；内建规则表只读
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（L9 落地：图 / 注册表的内部布局与求值内核）
 *      2026-10-23  rev2  动态内存归口：标准库动态容器全部换成经 Core 分配原语
 *                       申请、显式判 NULL 的缓冲（`ScratchBuf` / `AdBuf`）；
 *                       分配失败 ⇒ XM_OOM（28 篇 D-45 ③；25 篇 §3）
 *============================================================================*/
#ifndef XMATH_AUTODIFF_INTERNAL_GRAPHINTERNAL_H
#define XMATH_AUTODIFF_INTERNAL_GRAPHINTERNAL_H

#include "XMath/Autodiff/Graph.h"
#include "XMath/Autodiff/Registry.h"
#include "XMath/Core/Mem.h"

#include <atomic>
#include <cstdint>

/*
 * 公共头把 `XmAdGraph` / `XmAdRegistry` 声明为**不完整类型**；本文件补全它们
 * （C++ 里补全 C 的不透明结构体是标准做法：类型相同，公共头的 ABI 面不变）。
 * 补全体必须是 **POD**（盒式头 R1）：公共头承诺"布局私有，只经 XmAd* 接口访问"，
 * 而本仓禁 placement new ⇒ 只能 `XmMem_Alloc` + 手工初始化成员。
 */

/**
 * @brief 算子图的节点（**纯数据**：不含函数指针 ⇒ 图可序列化）。[INTERNAL]
 * @note 入边编号放在图的**共享参数池**里（节点只记 `argOffset` + `argc`）⇒ 变元
 *       元数算子（`XM_AD_OP_SUM`）不受固定数组长度限制，且池扩容不动节点。
 */
typedef struct XmAdGraphNode {
    XmAdOp  op;             ///< 节点算子
    int32_t argc;           ///< 入边元数
    int32_t argOffset;      ///< 入边在参数池中的起始下标
    int32_t inputIndex;     ///< 输入节点的取值序号（-1 = 非输入节点）
    double  constant;       ///< 常量值（isConstant 为 1 时有效）
    uint8_t isConstant;     ///< 1 = 常量节点
    uint8_t isInput;        ///< 1 = 输入节点
} XmAdGraphNode;

/**
 * @brief 注册表条目（**纯 POD**：无构造函数）。[INTERNAL]
 */
typedef struct XmAdRuleEntry {
    XmAdOp        op;              ///< 算子标识
    XmAdTier      tier;            ///< 精度档
    uint8_t       hasValue;        ///< 1 = 提供值求值函数
    uint8_t       hasForward;      ///< 1 = 提供前向规则
    uint8_t       hasReverse;      ///< 1 = 提供反向规则
    uint8_t       branchSensitive; ///< 1 = 算子含分支
    uint8_t       nondiffAtZero;   ///< 1 = 存在不可微点
    XmAdValueFn   value;           ///< 值求值函数
    XmAdForwardFn forward;         ///< 前向规则
    XmAdReverseFn reverse;         ///< 反向规则
    const char*   nondiffNote;     ///< 不可微点说明（ASCII 静态串）
} XmAdRuleEntry;

/**
 * @brief 算子图（不透明类型的补全体；**纯 POD**）。[INTERNAL]
 */
struct XmAdGraph {
    XmAdGraphNode* nodes;         ///< 节点数组
    int32_t        nodeCount;     ///< 节点数
    int32_t        nodeCap;       ///< 节点数组容量
    int32_t*       argPool;       ///< 入边编号池（各节点的入边连续存放）
    int32_t        argCount;      ///< 池中已用元素数
    int32_t        argCap;        ///< 池容量
    int32_t*       inputs;        ///< 输入节点编号（**创建序** ⇒ 求值取值序）
    int32_t        inputCount;    ///< 输入节点数
    int32_t        inputCap;      ///< 输入数组容量
    int32_t*       outputs;       ///< 被标记的输出节点编号（标记序）
    int32_t        outputCount;   ///< 输出数
    int32_t        outputCap;     ///< 输出数组容量
    uint8_t        finalized;     ///< 1 = 已终结化（结构冻结）
    uint8_t        evaluating;    ///< 1 = 正被求值（confined 守卫；原子访问）
    const XmAdRegistry* registry; ///< 绑定的注册表；NULL ⇒ 用内建规则表
};

/**
 * @brief 算子注册表（不透明类型的补全体；**纯 POD**）。[INTERNAL]
 */
struct XmAdRegistry {
    XmAdRuleEntry* rules; ///< 规则数组（按「算子 × 档」升序）
    int32_t         count; ///< 规则条数
    int32_t         cap;   ///< 规则数组容量
};

namespace xm {
namespace ad {

/// 规则侧栈缓冲的元数（超出则改用堆缓冲；变元元数算子用）
constexpr int32_t kStackArgc = 8;

/**
 * @brief 规则侧的**可变元数**暂存（栈缓冲优先；超出则经 Core 的分配原语）。[INTERNAL]
 * @param[in]  argc   元数；非负。
 * @param[out] status 构造结果：`XM_OK` 或分配失败码（`XM_OOM`）。
 * @note 规则函数指针的 ABI 里没有"暂存由谁提供"的参数 ⇒ 规则自己开暂存。
 *       **有界元数**的算子（argc ≤ 6 ≤ `kStackArgc`）⇒ 走栈缓冲 ⇒ **零堆分配**
 *       ⇒ 分配失败不可达；**变元元数**算子（`XM_AD_OP_SUM`，元数区间 [1, -1]）
 *       超栈时才向 Core 申请 ⇒ 分配失败必须**可报告**为 `XM_OOM`（25 篇 §3）。
 * @warning 构造后**必须**判 `status`：`status != XM_OK` 时 `data == nullptr`，
 *          此时使用 `data` 即崩。
 */
template <class T>
class ScratchBuf {
public:
    explicit ScratchBuf(int32_t argc, XmStatus& status);
    ~ScratchBuf();

    ScratchBuf(const ScratchBuf&) = delete;
    ScratchBuf& operator=(const ScratchBuf&) = delete;

    T* data{nullptr}; ///< 生效的缓冲（长度 = 构造时的 argc）

private:
    T stackBuf_[kStackArgc]{}; ///< 栈缓冲（有界元数用）
    T* heapBuf_{nullptr};      ///< 堆缓冲（变元元数用；经 XmMem_Alloc）
};

template <class T>
ScratchBuf<T>::ScratchBuf(int32_t argc, XmStatus& status) : data(stackBuf_)
{
    status = XM_OK;
    if (argc < 0) {
        status = XM_BAD_PARAM;
        data = nullptr;
        return;
    }
    if (argc <= kStackArgc) {
        return; /* 有界元数 ⇒ 栈缓冲 ⇒ 零堆分配 */
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(static_cast<size_t>(argc) * sizeof(T), &raw);
    if (!XM_SUCCEEDED(st)) {
        /* 分配失败必须被处理（25 篇 §3）：报 XM_OOM，**不**让进程终止 */
        status = st;
        data = nullptr;
        return;
    }
    T* fresh = static_cast<T*>(raw);
    for (int32_t i = 0; i < argc; ++i) {
        fresh[i] = T{}; /* 与栈缓冲同语义：全零（`XmMem_Alloc` 不清零） */
    }
    heapBuf_ = fresh;
    data = heapBuf_;
}

template <class T>
ScratchBuf<T>::~ScratchBuf()
{
    XmMem_Free(heapBuf_);
}

/**
 * @brief 求值用的堆缓冲（走 Core 的分配原语；分配失败可报告为 `XM_OOM`）。[INTERNAL]
 * @note 长度 = 节点数 / 输入数等**由调用方决定**的量 ⇒ 无可证上界 ⇒ 不可走
 *       "有界分配"路线（28 篇 D-45 ①）⇒ 只能走 ③：经 `XmMem_Alloc` 申请并
 *       **显式判 NULL** ⇒ 失败返回 `XM_OOM` 且**不写任何出参**（22 篇 §3.1）。
 * @note 本类型取代标准库动态容器：容器增长即向堆申请，且本仓禁异常
 *       ⇒ 分配失败会 `std::terminate`（进程终止）而非 `XM_OOM`（盒式头 R2）。
 */
template <class T>
class AdBuf {
public:
    AdBuf() = default;
    ~AdBuf();

    AdBuf(const AdBuf&) = delete;
    AdBuf& operator=(const AdBuf&) = delete;

    /// 分配 count 个元素并**清零**（失败 ⇒ 返回 XM_OOM；缓冲保持为空）
    /// @note 容量足够时**复用**既有块（与标准库容器的 `assign` 同语义），
    ///       只重新清零前 count 个元素 ⇒ 反复调用不产生分配抖动。
    XmStatus Assign(int32_t count);

    T* Data() const { return data_; }  ///< 元素首地址（长度 = Size()）
    int32_t Size() const { return size_; } ///< 元素个数
    T& operator[](int32_t i) { return data_[i]; }        ///< 第 i 个元素（调用方保证 i 合法）
    const T& operator[](int32_t i) const { return data_[i]; } ///< 第 i 个元素（同上）

private:
    T* data_{nullptr};
    int32_t size_{0};
};

template <class T>
AdBuf<T>::~AdBuf()
{
    XmMem_Free(data_);
}

template <class T>
XmStatus AdBuf<T>::Assign(int32_t count)
{
    if (count < 0) {
        return XM_BAD_PARAM;
    }
    if (count == 0) {
        XmMem_Free(data_);
        data_ = nullptr;
        size_ = 0;
        return XM_OK;
    }
    if (count <= size_) {
        /* 容量足够 ⇒ 复用既有块，只重新清零（`XmMem_Alloc` 不清零） */
        for (int32_t i = 0; i < count; ++i) {
            data_[i] = T{};
        }
        size_ = count;
        return XM_OK;
    }
    void* raw = nullptr;
    const XmStatus st = XmMem_Alloc(static_cast<size_t>(count) * sizeof(T), &raw);
    if (!XM_SUCCEEDED(st)) {
        /* 分配失败必须被处理（25 篇 §3）：报 XM_OOM，**不**让进程终止 */
        return st;
    }
    T* fresh = static_cast<T*>(raw);
    for (int32_t i = 0; i < count; ++i) {
        fresh[i] = T{};
    }
    XmMem_Free(data_);
    data_ = fresh;
    size_ = count;
    return XM_OK;
}

/* ── 内部工具 ───────────────────────────────────────────────────────────── */

/**
 * @brief 把 int32 数组扩容到至少 `need` 个元素（失败不改变原状）。[INTERNAL]
 */
XmStatus I32VecReserve(int32_t** data, int32_t* cap, int32_t need);

/**
 * @brief 把节点数组扩容到至少 `need` 个元素（失败不改变原状）。[INTERNAL]
 */
XmStatus AdNodeVecReserve(XmAdGraphNode** data, int32_t* cap, int32_t need);

/**
 * @brief 查一条规则（内部；找不到返回 `XM_INVALID_STATE`）。[INTERNAL]
 * @param[in]  reg  注册表实例；NULL ⇒ 查内建规则表。
 * @param[in]  op   算子标识。
 * @param[in]  tier 精度档。
 * @param[out] out  命中的规则条目；失败时不写。
 */
XmStatus AdRegistryFind(const XmAdRegistry* reg, XmAdOp op, XmAdTier tier, const XmAdRuleEntry** out);

/**
 * @brief 取内建规则表（只读；全库唯一一份）。[INTERNAL]
 * @param[out] count 规则条数；不可为 NULL。
 */
const XmAdRuleEntry* AdBuiltinRuleTable(int32_t* count);

/**
 * @brief 已声明的算子种数（含 `XM_AD_OP_UNKNOWN`；唯一可声明的算子总数）。[INTERNAL]
 */
int32_t AdDeclaredOpCount(void);

/**
 * @brief 算子标识是否合法（`XM_AD_OP_UNKNOWN` 视为**非法**）。[INTERNAL]
 */
bool AdOpValid(XmAdOp op);

/**
 * @brief 算子的元数区间（来自唯一的公式源 `OpArity`）。[INTERNAL]
 */
XmStatus AdOpArity(XmAdOp op, int32_t* argcMin, int32_t* argcMax);

/**
 * @brief 算子是否属于 L7 的**族级算子**（无对偶数实例化）。[INTERNAL]
 */
bool AdOpIsFamily(XmAdOp op);

/**
 * @brief 进入求值（confined 守卫）；已在求值 ⇒ `XM_INVALID_STATE`。[INTERNAL]
 */
inline XmStatus AdGraphEnterEval(XmAdGraph* g)
{
    std::atomic_ref<uint8_t> flag(g->evaluating);
    uint8_t expected = 0u;
    if (!flag.compare_exchange_strong(expected, 1u, std::memory_order_acq_rel)) {
        return XM_INVALID_STATE;
    }
    return XM_OK;
}

/**
 * @brief 退出求值（释放 confined 守卫）。[INTERNAL]
 */
inline void AdGraphLeaveEval(XmAdGraph* g)
{
    std::atomic_ref<uint8_t> flag(g->evaluating);
    flag.store(0u, std::memory_order_release);
}

} /* namespace ad */
} /* namespace xm */

#endif /* XMATH_AUTODIFF_INTERNAL_GRAPHINTERNAL_H */
