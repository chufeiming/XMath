/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Optim.h
 *  模块:   optim（L5 优化） / internal（层内共享基元）
 *  职责:   版本化结构校验、预留区校验、稀疏矩阵行取值、复步长与中心差分梯度
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 共享助手上提为层内私有头**：版本化结构校验、稀疏矩阵行取值、复步长与
 *      中心差分梯度都被 ≥2 个实现文件使用 ⇒ 按 01 篇 §7.2 提升到本目录并加 `XmI`
 *      前缀，**禁止各文件私持重复实现**（两处实现必然漂移）。
 *
 *      **R2 复步长在本层自实现**：L6 在 L5 之后，复用 L6 的微分后端就是**向上依赖**
 *      ⇒ 复步长与中心差分都在这里实现（09 篇 §3 的依赖纪律）。
 *
 *      **R3 稀疏矩阵只按 CSR / CSC 读取**：本层**不实现**新的稀疏格式，只消费 L4
 *      已有的存储；不支持的格式一律返回 false ⇒ 调用方映射为 `XM_UNSUPPORTED`。
 *
 *      **R4 层内临时缓冲一律走 Arena，分配失败报 `XM_OOM`**（28 篇 D-45 ③）：本仓
 *      以 `-fno-exceptions` 构建 ⇒ `std::vector` 分配失败会抛 `std::bad_alloc` ⇒
 *      **进程直接终止**而非返回状态码 ⇒ 与 25 篇 §3「分配失败必须被处理」冲突。
 *      故本层**零 `std::vector`**：临时缓冲取自 Core 的作用域 Arena（其公共契约
 *      明写"库内临时数据一律走 Arena"，`XMath/Core/Mem.h`），分配失败返回
 *      `XM_OOM`（正常返回码），失败路径**不写任何出参**（22 篇 §3.1）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/precision、core/status、sparse/formats
 *  导出:   xm::optim 命名空间下的层内共享助手（非公共面）
 *  不变量: ① 复步长的虚部步长恒为 kComplexStepH；② 稀疏矩阵行取值只写 out 的前 n 个
 *          元素，其余元素由调用方预先清零；③ 层内临时缓冲的分配失败恒映射为
 *          XM_OOM，绝不终止进程
 *  线程:   immutable（纯函数；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  层内临时缓冲改走 Core 的作用域 Arena（分配失败 ⇒ XM_OOM，
 *                        绝不终止进程）；新增 TempArena 与字节数溢出检测助手
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第一批 —— 层内共享基元）
 *============================================================================*/
#ifndef XMATH_OPTIM_INTERNAL_XMI_OPTIM_H
#define XMATH_OPTIM_INTERNAL_XMI_OPTIM_H

#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"

#include "XMath/Optim/Constraint.h"
#include "XMath/Optim/Objective.h"

#include <cstdint>
#include <cstring>

namespace xm {
namespace optim {

/// 复步长的虚部步长：截断 O(h²) ≈ 1e-60（远低于 eps ≈ 2.2e-16），且 h² 不下溢
/// @note 命名空间作用域的 `constexpr` 变量**自带内部链接**（C++17 起 constexpr 蕴含
///       const ⇒ 内部链接）⇒ **不需要** `inline`；写了 `inline` 反而会让只读常量表
///       失去门禁 L012 的豁免（该豁免按"声明以 const/constexpr 开头"识别）。
constexpr double kComplexStepH = 1e-30;

/// 中心差分的步长：截断 O(h²) ≈ 1e-10 相对、舍入 O(eps/h) ≈ 1e-11 相对
constexpr double kCentralDiffH = 1e-5;

/// "复步长与实步长不一致 ⇒ 目标函数不可解析"的相对阈值
constexpr double kNonAnalyticTol = 1e-5;

/// 中心差分自身舍入噪声的安全系数：噪声上界 ≈ eps·|f|/h，取 8 倍留足余量
constexpr double kFdNoiseFactor = 8.0;

/// 缓冲区字节数的溢出检测（25 篇 §2「尺寸乘积溢出 ⇒ 用 64 位中间量检测」）
/// @param[in]  count    元素个数；必须 >= 0
/// @param[in]  elemSize 单元素字节数；必须 > 0
/// @param[out] bytes    字节数（成功时写入）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_BAD_PARAM 参数非法（count 为负 / elemSize 非正 / out 为空）。
/// @retval XM_OOM       需求量溢出（超出可寻址范围 ⇒ 分配不可能成功）。
inline XmStatus CheckedBufferBytes(int64_t count, int64_t elemSize, int64_t* bytes)
{
    if ((count < 0) || (elemSize <= 0) || (bytes == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((count != 0) && (count > (INT64_MAX / elemSize))) {
        return XM_OOM;
    }
    *bytes = count * elemSize;
    return XM_OK;
}

/// 元素个数乘积的溢出检测（两个维度相乘**之前**先判 ⇒ 中间量不回绕）
/// @param[in]  a      左因子；必须 >= 0
/// @param[in]  b      右因子；必须 >= 0
/// @param[out] count 乘积（成功时写入）
/// @return XmStatus 成功返回 XM_OK。
/// @retval XM_BAD_PARAM 参数非法（因子为负 / out 为空）。
/// @retval XM_OOM       乘积溢出（超出可寻址范围 ⇒ 分配不可能成功）。
inline XmStatus CheckedCount(int64_t a, int64_t b, int64_t* count)
{
    if ((a < 0) || (b < 0) || (count == nullptr)) {
        return XM_BAD_PARAM;
    }
    if ((a != 0) && (b > (INT64_MAX / a))) {
        return XM_OOM;
    }
    *count = a * b;
    return XM_OK;
}

/// 作用域 Arena：层内临时数据的**唯一**取内存途径
///
/// **为什么不用 `std::vector`**：本仓以 `-fno-exceptions` 构建（根 `CMakeLists.txt`）
/// ⇒ 容器分配失败会抛 `std::bad_alloc` ⇒ 进程直接终止，**不是** `XM_OOM` ⇒ 与
/// 25 篇 §3「分配失败必须被处理」冲突（28 篇 D-45 ③：数学层禁用会抛异常的容器）。
///
/// **为什么走 Arena 而不是 `XmMem_Alloc`**：Core 的公共契约明写"库内临时数据一律走
/// Arena"（`XMath/Core/Mem.h` 的 `XmMem_Alloc` @note）⇒ Arena 的整体释放语义让
/// 释放路径收敛到析构函数**一处** ⇒ 任何失败分支都不可能漏释放。
class TempArena {
public:
    /// 创建 Arena（配额不限）；创建失败时 Get() 返回 NULL ⇒ 后续分配一律报 XM_OOM
    TempArena()
    {
        (void)XmArena_Create(0, &m_arena);
    }

    /// 释放全部块（异常禁用 ⇒ 释放路径只能靠析构，早退分支不会漏释放）
    ~TempArena()
    {
        XmArena_Destroy(m_arena);
    }

    TempArena(const TempArena&) = delete;
    TempArena& operator=(const TempArena&) = delete;

    /// 取 Arena 指针（创建失败时为 NULL）
    XmArena* Get() const
    {
        return m_arena;
    }

    /// 取一块 count 个 double 的零初始化缓冲
    /// @param[in]  count 元素个数；必须 >= 0
    /// @param[out] out   缓冲指针（失败时不写）
    /// @return XmStatus 成功返回 XM_OK。
    /// @retval XM_BAD_PARAM out 为空或 count 为负。
    /// @retval XM_OOM       Arena 未建成 / 分配失败 / 需求量溢出。
    XmStatus AllocDoubles(int64_t count, double** out) const
    {
        if (out == nullptr) {
            return XM_BAD_PARAM;
        }
        *out = nullptr;
        void* raw = nullptr;
        const XmStatus st = AllocRaw(count, static_cast<int64_t>(sizeof(double)), &raw);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        *out = static_cast<double*>(raw);
        return XM_OK;
    }

    /// 取一块 count 个 elemSize 字节的零初始化缓冲（非 double 元素用）
    /// @param[in]  count    元素个数；必须 >= 0
    /// @param[in]  elemSize 单元素字节数；必须 > 0
    /// @param[out] out      缓冲指针（失败时不写）
    /// @return XmStatus 成功返回 XM_OK。
    /// @retval XM_BAD_PARAM 参数非法。
    /// @retval XM_OOM       Arena 未建成 / 分配失败 / 需求量溢出。
    XmStatus AllocRaw(int64_t count, int64_t elemSize, void** out) const
    {
        if (out == nullptr) {
            return XM_BAD_PARAM;
        }
        *out = nullptr;
        int64_t bytes = 0;
        const XmStatus st = CheckedBufferBytes(count, elemSize, &bytes);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        if (m_arena == nullptr) {
            return XM_OOM;
        }
        void* raw = nullptr;
        const XmStatus a = XmArena_Alloc(m_arena, static_cast<size_t>(bytes), &raw);
        if (!XM_SUCCEEDED(a)) {
            /* XM_OOM：超出配额或系统内存不足（Core 只返回码，不抛异常） */
            return a;
        }
        if ((raw != nullptr) && (bytes > 0)) {
            std::memset(raw, 0, static_cast<size_t>(bytes));
        }
        *out = raw;
        return XM_OK;
    }

private:
    XmArena* m_arena = nullptr;
};

/// 版本化结构的尺寸校验（22 篇 §2.1：接受 **大于等于** 当前尺寸的 structSize）
inline bool StructSizeOk(uint32_t given, uint32_t expected)
{
    return given >= expected;
}

/// 尾部预留区必须全为 0（22 篇 §2.1）；非 0 属调用方违约
inline bool ReservedZero(const uint8_t* reserved, int64_t count)
{
    for (int64_t i = 0; i < count; ++i) {
        if (reserved[i] != 0u) {
            return false;
        }
    }
    return true;
}

/// 向量是否全为有限值（NaN / Inf ⇒ 数值失效，03 篇 §5）
bool AllFinite(const double* v, int64_t n);

/// 无穷范数
double InfNorm(const double* v, int64_t n);

/// 稀疏矩阵的行取值（CSR / CSC）；不支持的格式或缺值 ⇒ 返回 false
/// @note out 的前 n 个元素由调用方预先清零；本函数只做累加
bool SparseRow(const XmSparseMatrix* a, int64_t row, double* out, int64_t n);

/// 稀疏矩阵与向量相乘（c = A x）；不支持的格式或缺值 ⇒ 返回 false
bool SparseMatVec(const XmSparseMatrix* a, const double* x, double* c, int64_t m, int64_t n);

/// 复步长梯度（层内自实现；虚部步长 kComplexStepH）
/// @param[out] evals 本次消耗的目标求值次数（成功时为 n）
XmStatus ComplexStepGradient(const XmOptimObjective* obj, const double* x, int64_t n, double* g,
                              int64_t* evals);

/// 中心差分梯度（仅用于"复步长与实步长是否一致"的非解析性探测）
/// @param[out] evals 本次消耗的目标求值次数
/// @param[out] valueScale 探测点上 |f| 的最大值（中心差分自身舍入噪声的尺度；可为 NULL）
XmStatus CentralDiffGradient(const XmOptimObjective* obj, const double* x, int64_t n, double* g,
                              int64_t* evals, double* valueScale);

/// 计算约束值向量（归一后的 c）；BOUNDS / NONE 形态下 c 无内容
/// @param[out] evals 本次消耗的约束求值次数（可为 NULL）
XmStatus ConstraintValuesOf(const XmOptimProblem* p, const double* x, double* c, int64_t* evals);

/// 由约束值与变量值计算最大约束违反量（c 在 BOUNDS / NONE 形态下可为 NULL）
double ViolationOf(const XmOptimProblem* p, const double* x, const double* c);

} /* namespace optim */
} /* namespace xm */

#endif /* XMATH_OPTIM_INTERNAL_XMI_OPTIM_H */
