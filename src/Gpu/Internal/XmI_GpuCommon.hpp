/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_GpuCommon.hpp
 *  模块:   gpu（横切-G GPU 加速） / internal（层内私有工具）
 *  职责:   单位舍入与 γ 因子、补偿累加器、结合序归约核、策略与后端探针
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 γ 因子与补偿累加器按 L8 的既有实现同源同口径**
 *      （`src/Stats/Internal/XmI_Sum.hpp`）：单位舍入 `u = 2⁻⁵³`、
 *      `γ_k = k·u/(1−k·u)`（朴素求和）、`γ_c = 2u + 2·γ_n·u`（Neumaier 补偿求和）。
 *      ⇒ 本层**不复造**第二份口径（01 篇 §7.2：静态助手被 ≥2 个文件使用 ⇒ 提升到
 *      层内 `Internal/` 私有头；同一口径**只许一份**）。
 *
 *      **R2 三种结合序都必须是「完全确定」的**（17 篇 §4.5 / 03 篇 §6.2 固定求和顺序）：
 *      树形归约的递归二分点 `mid = lo + (hi−lo)/2` 只由**元素个数**决定；顺序归约与
 *      补偿归约都是**从左到右**⇒ 三者都**不依赖线程调度、不依赖设备**⇒ 在 CPU 参考
 *      后端上**逐位可复现**。
 *
 *      **R3 误差界的量纲来源只有一个**：`Σ|x_i|` 的**上界**由**补偿求和**给出并按
 *      `/(1−γ_c)` 取上界（浮点累加可能**低于**真值 ⇒ 直接拿累加结果当上界会得到一个
 *      **偏小**的界 ⇒ 那就不是上界，03 篇 §3.1）。
 *
 *      **R4 读调用方的枚举字段必须走「整型视图」**：本层承诺「策略字段非法 ⇒
 *      `XM_BAD_PARAM`」（17 篇 §4）⇒ 库**必须能读出**调用方塞进来的脏枚举值；
 *      但**读一个取值域外的枚举值本身就是未定义行为**（枚举对象的值必须是其某个
 *      枚举子的值）⇒ 消毒器（`-fsanitize=undefined` 的 `enum` 检查）会报
 *      「load of value 99, which is not a valid value」⇒ 本头提供 `EnumRaw`：
 *      用 `memcpy` 把**字节**搬进整型 ⇒ **不产生枚举类型的 load** ⇒ 既读得到
 *      脏值，又能判红，且不触发 UB 诊断。
 *------------------------------------------------------------------------------
 *  依赖:   gpu/device（公共契约面）、core/precision（Xm_IsNaN、Xm_IsInf）、core/status
 *  导出:   xm::gpu::UnitRoundoff、xm::gpu::GammaK、xm::gpu::GammaComp、
 *          xm::gpu::NeumaierSum、xm::gpu::BackendCaps、xm::gpu::ProbeBackend、
 *          xm::gpu::InputClass、xm::gpu::ClassifyInput、xm::gpu::DefaultPolicy、
 *          xm::gpu::PolicyFieldsOk、xm::gpu::EffectiveBatchSize、xm::gpu::TreeDepth、
 *          xm::gpu::OrderGamma、xm::gpu::SumSequential、xm::gpu::SumTree、
 *          xm::gpu::SumCompensated、xm::gpu::MinOf、xm::gpu::MaxOf、xm::gpu::AbsSumBound、
 *          xm::gpu::SqSumBound、xm::gpu::EnumRaw
 *  不变量: ① GammaK(k) 随 k 单调递增；`k·u >= 1/2` 时返回 +inf（因子不可用）；
 *          ② SumTree 的结合序**只由** count 决定（与输入值无关）；
 *          ③ AbsSumBound / SqSumBound 返回的值**不小于**对应的精确和
 *  线程:   immutable（累加器是调用方持有的值对象；无全局可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev1  初版（W-GPU：横切-G 层内私有工具首批）
 *      2026-11-15  rev2  新增 `EnumRaw`（整型视图读枚举字段）⇒ `PolicyFieldsOk`
 *                   改走整型视图 ⇒ 修 UBSan 抓出的**枚举越界 load**
 *                   （调用方塞脏枚举值时，枚举类型的 load 本身是 UB）
 *============================================================================*/
#ifndef XMATH_GPU_INTERNAL_XMI_GPUCOMMON_H
#define XMATH_GPU_INTERNAL_XMI_GPUCOMMON_H

#include "XMath/Gpu/Device.h"
#include "XMath/Gpu/Reduce.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <type_traits>

/* ───────────────────────────────────────────────────────────────────────────
 * 上下文的**私有布局**（只在层内可见；公共面只见**不透明句柄**）
 *
 * ★ **必须在全局作用域定义**：公共头里 `XmGpuContext` 是
 *   `typedef struct XmGpuContext XmGpuContext;`（**全局作用域**的前置声明）
 *   ⇒ 补全定义也必须在全局作用域，否则它是**另一个类型**
 *   （`xm::gpu::XmGpuContext` ≠ `::XmGpuContext`）⇒ 编译期报
 *   「invalid use of incomplete type」。
 * @note 布局私有 ⇒ 调用方只能经 `XmGpu*` 接口访问（17 篇 §2.1）。
 * ──────────────────────────────────────────────────────────────────────── */
struct XmGpuContext {
    int32_t      deviceIndex;  ///< 实际承载的设备（-1 = CPU 参考后端）
    XmGpuBackend backend;      ///< 实际承载的后端
};

namespace xm {
namespace gpu {

/// 位型判零（22 篇 §4：**禁**浮点 `==` / `!=` 作逻辑判断）
/// @param[in] x 待检实数
/// @return true 表示 x 的**数值**为 0（`+0` 与 `−0` 都算）
inline bool IsZeroBit(double x)
{
    return (std::bit_cast<uint64_t>(x) & 0x7FFFFFFFFFFFFFFFULL) == 0ULL;
}

/// 单位舍入 u = 2⁻⁵³（f64 档；DBL_EPSILON 的二分之一）
constexpr double UnitRoundoff = 1.1102230246251565404236316680908203125e-16;

/// 朴素求和的累积舍入因子 γ_k = k·u/(1−k·u)
/// @param[in] k 运算次数（非负）
/// @return γ_k；`k·u >= 1/2` 时返回 +inf（该因子不可用 ⇒ 上界只能给"未知"）
inline double GammaK(double k)
{
    if (!(k >= 0.0)) {
        return 0.0;
    }
    const double ku = k * UnitRoundoff;
    if (!(ku < 0.5)) {
        return HUGE_VAL;
    }
    return ku / (1.0 - ku);
}

/// 补偿求和（Neumaier）的累积舍入因子 γ_c = 2u + 2·γ_n·u
/// @param[in] n 累加项数（>= 1）
/// @return γ_c；`n·u >= 1/2` 时返回 +inf（因子不可用）
inline double GammaComp(double n)
{
    if (!(n >= 1.0)) {
        return 0.0;
    }
    const double ku = n * UnitRoundoff;
    if (!(ku < 0.5)) {
        return HUGE_VAL;
    }
    const double gn = ku / (1.0 - ku);
    return 2.0 * UnitRoundoff + 2.0 * gn * UnitRoundoff;
}

/// 补偿求和累加器（Neumaier）：把求和误差从 O(n·u) 压到 O(u²)
/// @note 累加**严格串行**：顺序 = 调用顺序 ⇒ 同一输入两次累加**逐位相同**。
/// @note 累加器的用法是"值对象"：调用方持有实例 ⇒ **无全局可变状态**。
class NeumaierSum {
public:
    /// 累加一个数（串行；顺序 = 调用顺序）
    void Add(double x)
    {
        const double t = sum_ + x;
        if (std::fabs(sum_) >= std::fabs(x)) {
            comp_ += (sum_ - t) + x;
        } else {
            comp_ += (x - t) + sum_;
        }
        sum_ = t;
    }

    /// 当前总和（补偿项已并入）
    double Total() const
    {
        return sum_ + comp_;
    }

private:
    double sum_ = 0.0;   ///< 主和（高位部分）
    double comp_ = 0.0;  ///< 补偿项（低位部分）
};

/// 后端能力（**运行期**探测结果）
struct BackendCaps {
    bool hasGpuBackend;   ///< 本构建是否含可用的 GPU 后端
    int32_t deviceCount;  ///< GPU 设备数
};

/// 探测本构建的后端能力（**单一真值源**；Device / Reduce / Oracle 共用）
/// @note ★ **本版恒报「无 GPU 后端」**：编译期能力宏 `XM_HAVE_CUDA` 只是**构建开关**，
///       **不等于**「后端已实现」⇒ 这里**不得**因开关打开就报 true（假阳性）。
BackendCaps ProbeBackend();

/// 输入分类（异常值判定走**位型**，不用比较，03 篇 §5.2）
enum class InputClass {
    Ok = 0,      ///< 全部有限
    HasNaN = 1,  ///< 含 NaN（入参坏 ⇒ XM_BAD_PARAM）
    HasInf = 2   ///< 含 ±Inf（定义域外 ⇒ XM_DOMAIN）
};

/// 扫描输入缓冲的异常值
/// @param[in] values 输入缓冲
/// @param[in] count  元素个数
/// @return InputClass 分类结果
inline InputClass ClassifyInput(const double* values, int64_t count)
{
    for (int64_t i = 0; i < count; ++i) {
        if (Xm_IsNaN(values[i])) {
            return InputClass::HasNaN;
        }
        if (Xm_IsInf(values[i])) {
            return InputClass::HasInf;
        }
    }
    return InputClass::Ok;
}

/// 默认策略（`policy == NULL` 时使用；与 17 篇 §2.2 的默认值一致）
/// @note 归约顺序取**树形**（17 篇 §2.2 的默认）；确定性取 `XM_GPU_DET_NONE`
///       （**不**默认承诺确定性：承诺由调用方选）。
inline XmGpuPolicy DefaultPolicy()
{
    XmGpuPolicy p;
    std::memset(&p, 0, sizeof p);
    p.structSize = static_cast<uint32_t>(sizeof(XmGpuPolicy));
    p.deviceIndex = -1;
    p.batchSize = 0;
    p.determinism = XM_GPU_DET_NONE;
    p.reduceOrder = XM_GPU_REDUCE_TREE;
    p.requireDevice = 0u;
    p.requireFullPrecision = 0u;
    for (int i = 0; i < 6; ++i) {
        p.reserved[i] = 0u;
    }
    return p;
}

/// **整型视图**读一个枚举字段（读**字节**，**不**做枚举类型的 load）
/// @param[in] field 枚举字段的地址（非空）
/// @return 该字段的底层整型取值（**不判**是否落在枚举的取值域内 ⇒ 调用方自己判红）
/// @note ★ **为什么需要它**：本层承诺「策略字段非法 ⇒ `XM_BAD_PARAM`」（17 篇 §4）
///   ⇒ 库**必须能读出**调用方塞进来的脏枚举值；但**读一个取值域外的枚举值
///   本身就是未定义行为**（枚举对象的值必须是其某个枚举子的值）⇒ 消毒器
///   （`-fsanitize=undefined` 的 `enum` 检查）会报「load of value 99, which is
///   not a valid value for type 'XmGpuReduceOrder'」⇒ 改用 `memcpy` 把**字节**
///   搬进整型 ⇒ **不产生枚举类型的 load** ⇒ 既读得到脏值，又能判红，且不触发
///   UB 诊断（R12 收口期实测抓到，见 26 篇 A-240）。
/// @note **不用 `static_cast`**：`static_cast` 一个越界整数到枚举类型**本身
///   就是 UB**（与 `memcpy` 的字节搬运不是一回事）。
template <typename EnumT>
inline std::underlying_type_t<EnumT> EnumRaw(const EnumT* field)
{
    static_assert(std::is_enum<EnumT>::value, "EnumRaw 只接受枚举类型");
    using Raw = std::underlying_type_t<EnumT>;
    static_assert(sizeof(Raw) == sizeof(EnumT), "枚举对象与其底层整型必须等宽");
    Raw raw{};
    std::memcpy(&raw, field, sizeof raw);
    return raw;
}

/// 策略字段的合法性（**不含** `structSize` 与空指针判定，那两项由调用方做）
/// @param[in] p 策略（已判非空）
/// @return true = 字段合法
/// @note ⚠ **两个枚举字段走整型视图读**（`EnumRaw`）：调用方可能塞了取值域外的
///   值，而本层的承诺正是「策略字段非法 ⇒ `XM_BAD_PARAM`」（17 篇 §4）⇒ 必须
///   **能安全读出脏值**；直接用枚举类型读它**本身就是 UB**（UBSan `enum` 检查
///   会报「load of value 99」⇒ R12 收口期实测抓到）。
inline bool PolicyFieldsOk(const XmGpuPolicy* p)
{
    if (p->deviceIndex < -1) {
        return false;
    }
    if (p->batchSize < 0) {
        return false;
    }
    const int64_t det = static_cast<int64_t>(EnumRaw(&p->determinism));
    if ((det != static_cast<int64_t>(XM_GPU_DET_NONE)) &&
        (det != static_cast<int64_t>(XM_GPU_DET_REPRODUCIBLE)) &&
        (det != static_cast<int64_t>(XM_GPU_DET_VERIFIED))) {
        return false;
    }
    const int64_t ord = static_cast<int64_t>(EnumRaw(&p->reduceOrder));
    if ((ord != static_cast<int64_t>(XM_GPU_REDUCE_TREE)) &&
        (ord != static_cast<int64_t>(XM_GPU_REDUCE_SEQUENTIAL)) &&
        (ord != static_cast<int64_t>(XM_GPU_REDUCE_COMPENSATED))) {
        return false;
    }
    return true;
}

/// 实际采用的批大小（`policy->batchSize == 0` 时由实现选取）
/// @param[in] p     策略（已判非空）
/// @param[in] count 输入元素个数
/// @return 批大小（>= 1）
/// @note 默认批大小取 **1024**（固定常量 ⇒ 同一 `count` 恒得同一批次数 ⇒ 可复现）。
inline int64_t EffectiveBatchSize(const XmGpuPolicy* p, int64_t count)
{
    (void)count;
    if (p->batchSize > 0) {
        return p->batchSize;
    }
    // 默认批大小取 **1024**（固定常量 ⇒ 同一 `count` 恒得同一批次数 ⇒ 可复现）。
    return 1024;
}

/// 树形归约的**最大深度**（= ceil(log2(count))；`count <= 1` 时为 0）
/// @param[in] count 元素个数
/// @return 深度
inline int64_t TreeDepth(int64_t count)
{
    int64_t depth = 0;
    int64_t m = count;
    while (m > 1) {
        m = (m + 1) / 2;
        ++depth;
    }
    return depth;
}

/// 结合序对应的**累积舍入因子** γ（该结合序下的累积运算次数）
/// @param[in] order 结合序
/// @param[in] count 元素个数
/// @return γ 因子（`TREE` 用树深、`SEQUENTIAL` 用 n−1、`COMPENSATED` 用 γ_c）
inline double OrderGamma(XmGpuReduceOrder order, int64_t count)
{
    if (order == XM_GPU_REDUCE_COMPENSATED) {
        return GammaComp(static_cast<double>(count));
    }
    if (order == XM_GPU_REDUCE_TREE) {
        return GammaK(static_cast<double>(TreeDepth(count)));
    }
    return GammaK(static_cast<double>(count - 1));
}

/// 顺序求和（**固定结合序**：严格从左到右）
/// @param[in] values 输入缓冲
/// @param[in] count  元素个数
/// @return 求和结果
inline double SumSequential(const double* values, int64_t count)
{
    double sum = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        sum += values[i];
    }
    return sum;
}

/// 树形求和的递归体（区间 `[lo, hi)`；二分点 `mid = lo + (hi−lo)/2`）
inline double SumTreeRange(const double* values, int64_t lo, int64_t hi)
{
    if (hi - lo == 1) {
        return values[lo];
    }
    const int64_t mid = lo + (hi - lo) / 2;
    return SumTreeRange(values, lo, mid) + SumTreeRange(values, mid, hi);
}

/// 树形求和（**平衡二叉**；结合序**只由 count 决定** ⇒ 逐位可复现）
/// @param[in] values 输入缓冲
/// @param[in] count  元素个数
/// @return 求和结果
inline double SumTree(const double* values, int64_t count)
{
    if (count <= 0) {
        return 0.0;
    }
    return SumTreeRange(values, 0, count);
}

/// 补偿求和（Neumaier；**固定结合序**：从左到右）
/// @param[in] values 输入缓冲
/// @param[in] count  元素个数
/// @return 求和结果
inline double SumCompensated(const double* values, int64_t count)
{
    NeumaierSum acc;
    for (int64_t i = 0; i < count; ++i) {
        acc.Add(values[i]);
    }
    return acc.Total();
}

/// 平方和的**顺序**归约（从左到右；叶子处做平方）
inline double SqSumSequential(const double* values, int64_t count)
{
    double sum = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        sum += values[i] * values[i];
    }
    return sum;
}

/// 平方和的**树形**归约的递归体（区间 `[lo, hi)`；叶子处做平方）
inline double SqSumTreeRange(const double* values, int64_t lo, int64_t hi)
{
    if (hi - lo == 1) {
        return values[lo] * values[lo];
    }
    const int64_t mid = lo + (hi - lo) / 2;
    return SqSumTreeRange(values, lo, mid) + SqSumTreeRange(values, mid, hi);
}

/// 平方和的**树形**归约（**平衡二叉**；结合序只由 count 决定）
inline double SqSumTree(const double* values, int64_t count)
{
    if (count <= 0) {
        return 0.0;
    }
    return SqSumTreeRange(values, 0, count);
}

/// 平方和的**补偿**归约（Neumaier；从左到右）
inline double SqSumCompensated(const double* values, int64_t count)
{
    NeumaierSum acc;
    for (int64_t i = 0; i < count; ++i) {
        acc.Add(values[i] * values[i]);
    }
    return acc.Total();
}

/// 取最小值（**不做任何算术** ⇒ 误差恒为 0）
/// @note `±0` 的取法：从**第一个**元素起、只在**严格小于**时替换 ⇒ `{+0, −0}` 取 `+0`。
inline double MinOf(const double* values, int64_t count)
{
    double best = values[0];
    for (int64_t i = 1; i < count; ++i) {
        if (values[i] < best) {
            best = values[i];
        }
    }
    return best;
}

/// 取最大值（**不做任何算术** ⇒ 误差恒为 0）
/// @note `±0` 的取法：从**第一个**元素起、只在**严格大于**时替换 ⇒ `{+0, −0}` 取 `+0`。
inline double MaxOf(const double* values, int64_t count)
{
    double best = values[0];
    for (int64_t i = 1; i < count; ++i) {
        if (values[i] > best) {
            best = values[i];
        }
    }
    return best;
}

/// `Σ|x_i|` 的**可证上界**（补偿求和 + `/(1−γ_c)`）
/// @param[in] values 输入缓冲
/// @param[in] count  元素个数
/// @return 上界（>= 精确的 Σ|x_i|）
/// @note 浮点累加可能**低于**真值 ⇒ 直接用累加结果当上界会得到**偏小**的界 ⇒ 那就
///       不是上界（03 篇 §3.1）⇒ 必须除以 `(1−γ_c)`。
inline double AbsSumBound(const double* values, int64_t count)
{
    if (count <= 0) {
        return 0.0;
    }
    NeumaierSum acc;
    for (int64_t i = 0; i < count; ++i) {
        acc.Add(std::fabs(values[i]));
    }
    const double gamma = GammaComp(static_cast<double>(count));
    if (!(gamma < 1.0)) {
        return HUGE_VAL;
    }
    return acc.Total() / (1.0 - gamma);
}

/// `Σ x_i²` 的**可证上界**（补偿求和 + 平方自身的舍入余量）
/// @param[in] values 输入缓冲
/// @param[in] count  元素个数
/// @return 上界（>= 精确的 Σ x_i²）
/// @note 平方本身带 `u` 的相对误差（`|fl(x²) − x²| <= u·x²`）⇒ 上界要额外除以
///       `(1−u)` ⇒ 两份舍入（平方 + 求和）各占一份。
inline double SqSumBound(const double* values, int64_t count)
{
    if (count <= 0) {
        return 0.0;
    }
    NeumaierSum acc;
    for (int64_t i = 0; i < count; ++i) {
        acc.Add(values[i] * values[i]);
    }
    const double gamma = GammaComp(static_cast<double>(count));
    if (!(gamma < 1.0)) {
        return HUGE_VAL;
    }
    const double oneMinusU = 1.0 - UnitRoundoff;
    return acc.Total() / (1.0 - gamma) / oneMinusU;
}

/// 策略解析（校验 + 默认值；**唯一实现**在 `src/Gpu/Policy.cpp`）
/// @param[in]  policy 调用方策略（NULL ⇒ 默认策略）
/// @param[out] out    解析后的策略（已填默认值，字段合法）
/// @return XmStatus 成功返回 XM_OK；策略非法返回 XM_BAD_PARAM。
XmStatus ResolvePolicy(const XmGpuPolicy* policy, XmGpuPolicy* out);

/// 归约核（**算术族**：sum / norm2 / mean；层内唯一实现**在** `src/Gpu/Reduce.cpp`）
/// @param[in]  kind   归约族（**只接受** SUM / NORM2 / MEAN；其余 ⇒ `XM_BAD_PARAM`）
/// @param[in]  policy 执行策略（NULL ⇒ 默认策略）
/// @param[in]  values 输入缓冲
/// @param[in]  count  元素个数
/// @param[out] result 归约结果；失败时不写
/// @param[out] err    误差上界；失败时不写
/// @param[out] info   结果信息；失败时不写
/// @return XmStatus 成功返回 XM_OK；运算中产生 ±Inf（上溢）返回 XM_NUMERIC。
/// @note ★ **为什么算术族与极值族分成两个核**：min / max **只挑一个已有的输入值**
///       （不做任何算术）⇒ 它们**永远不可能**上溢 ⇒ 公共头里**不该**为它们登记
///       `XM_NUMERIC`（登记一个到不了的码 = 谎报可达性，retvallist 反向判据）。
///       共用一个核会让静态分析把核内所有码传播给每个公共入口（retvallist 按**函数名**
///       解析被调函数并取码集并集）⇒ 拆分是让「登记的码集 == 实现的可达码集」成立
///       的**唯一**办法。
XmStatus XmGpu_ReduceCore(XmGpuReduceKind kind, const XmGpuPolicy* policy,
                           const double* values, int64_t count, double* result,
                           XmErrBound* err, XmGpuResultInfo* info);

/// 归约核（**极值族**：min / max —— **不做任何算术**；实现**在** `src/Gpu/Reduce.cpp`）
/// @param[in]  kind   归约族（**只接受** MIN / MAX；其余 ⇒ `XM_BAD_PARAM`）
/// @param[in]  policy 执行策略（NULL ⇒ 默认策略）
/// @param[in]  values 输入缓冲
/// @param[in]  count  元素个数
/// @param[out] result 归约结果；失败时不写
/// @param[out] err    误差上界；失败时不写（本族恒为 `{0, 0}`）
/// @param[out] info   结果信息；失败时不写
/// @return XmStatus 成功返回 XM_OK。
/// @note 本核**只返回** XM_OK / XM_BAD_PARAM / XM_DOMAIN / XM_UNSUPPORTED ——
///       **不返回 XM_NUMERIC**（见 `XmGpu_ReduceCore` 的说明）。
XmStatus XmGpu_ReduceExtremumCore(XmGpuReduceKind kind, const XmGpuPolicy* policy,
                                   const double* values, int64_t count, double* result,
                                   XmErrBound* err, XmGpuResultInfo* info);

} /* namespace gpu */
} /* namespace xm */

#endif /* XMATH_GPU_INTERNAL_XMI_GPUCOMMON_H */
