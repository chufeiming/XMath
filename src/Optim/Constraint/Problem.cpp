/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Problem.cpp
 *  模块:   optim（L5 优化） / constraint（约束统一表达的实现）
 *  职责:   问题合法性校验、约束值向量计算与最大约束违反量 v(x)
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 校验必须挡住"带病下钻"**：公共入口的所有非法输入都返回结构化错误码，
 *      **绝不**带着不一致的维度与指针进入计算（01 篇 §8「API 边界校验」）。
 *      `structSize` 的口径是 22 篇 §2.1：**小于**当前尺寸 ⇒ `XM_BAD_PARAM`；大于
 *      当前尺寸 ⇒ 按已知字段读取、忽略尾部未知字段。
 *
 *      **R2 违反量是本层唯一的实现**：四类约束归一后共用同一段区间比较 ⇒ 同一物理
 *      约束用不同 kind 表达时算出的 v(x) 相同（09 篇 §6 锚点 1）。
 *
 *      **R3 约束回调的错误原样传播**：定义域外（`XM_DOMAIN`）不得被改写成"违反量
 *      很大"——两者的处置动作完全不同（改参数 vs 改问题）。
 *
 *      **R4 违反量计算用的约束值向量取自 Arena**：长度等于约束条数 m（调用方给定，
 *      **无固定上界** ⇒ 不能靠"限死维度"让分配失败不可达）⇒ 走 28 篇 D-45 ③：经
 *      Core 的分配原语取内存、显式判失败、返回 `XM_OOM` 且不写 violation。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/precision、core/status、sparse/formats、optim/constraint、
 *          optim/internal
 *  导出:   XmOptim_ValidateProblem、XmOptim_ConstraintValues、XmOptim_ConstraintViolation
 *  不变量: ① 失败路径不写 c / violation / err（22 篇 §3.1）；② v(x) 恒 >= 0，
 *          无约束时恒为 0；③ 线性约束的 A 为 NULL ⇒ XM_BAD_PARAM
 *  线程:   immutable（纯函数；回调自身的线程安全由调用方负责）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev2  违反量计算的约束值向量改走 Core 的作用域 Arena
 *                        （分配失败 ⇒ XM_OOM，绝不终止进程）
 *      2026-10-22  rev1  初版（L5-T1：L5 优化层第一批 —— 约束统一表达的实现）
 *============================================================================*/
#include "XMath/Optim/Constraint.h"

#include "Optim/Internal/XmI_Optim.h"

#include <cmath>
#include <cstring>
#include <limits>

namespace {

/// 校验问题的主体（供三个公共入口共用）
XmStatus ValidateProblemCore(const XmOptimProblem* p)
{
    if (p == nullptr) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::StructSizeOk(p->structSize, sizeof(XmOptimProblem))) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::ReservedZero(p->reserved, 7)) {
        return XM_BAD_PARAM;
    }
    if (p->n <= 0) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::StructSizeOk(p->objective.structSize, sizeof(XmOptimObjective))) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::ReservedZero(p->objective.reserved, 7)) {
        return XM_BAD_PARAM;
    }
    if (p->objective.n != p->n) {
        return XM_BAD_PARAM;
    }
    if (p->objective.evaluate == nullptr) {
        return XM_BAD_PARAM;
    }
    if (p->m < 0) {
        return XM_BAD_PARAM;
    }

    /* 约束类别是**枚举类型字段**：调用方可能塞入越界值（负路径测试正是构造这种
     * 值）⇒ 按 C++ 标准，对**值越界**的枚举对象做类型化读取是**未定义行为**
     * （UBSan 的 -fsanitize=enum 会当场报 "load of value 99, which is not a valid
     * value for type 'XmConstraintKind'" 并中止进程）⇒ 这里**按字节取原始整数**，
     * 在整数域判范围后再解释，**全程不做枚举类型化读取**。 */
    static_assert(sizeof(XmConstraintKind) == sizeof(uint32_t),
                  "约束类别的原始表示按 4 字节读取；枚举宽度变化时须同步改此处");
    uint32_t kindRaw = 0;
    std::memcpy(&kindRaw, &p->constraintKind, sizeof kindRaw);

    switch (kindRaw) {
    case static_cast<uint32_t>(XM_CONSTR_NONE):
        if (p->m != 0) {
            return XM_BAD_PARAM;
        }
        return XM_OK;
    case static_cast<uint32_t>(XM_CONSTR_BOUNDS):
        /* 边界约束作用在变量本身 ⇒ 不构成约束向量 ⇒ m 恒为 0 */
        if (p->m != 0) {
            return XM_BAD_PARAM;
        }
        return XM_OK;
    case static_cast<uint32_t>(XM_CONSTR_LINEAR):
        if (p->A == nullptr) {
            /* 线性约束必须有矩阵（09 篇 §6 锚点 2） */
            return XM_BAD_PARAM;
        }
        if (p->A->cols != p->n) {
            return XM_BAD_PARAM;
        }
        if (p->A->rows < p->m) {
            return XM_BAD_PARAM;
        }
        return XM_OK;
    case static_cast<uint32_t>(XM_CONSTR_GENERAL):
        if (!xm::optim::StructSizeOk(p->constraint.structSize, sizeof(XmOptimConstraint))) {
            return XM_BAD_PARAM;
        }
        if (!xm::optim::ReservedZero(p->constraint.reserved, 7)) {
            return XM_BAD_PARAM;
        }
        if (p->constraint.m != p->m) {
            return XM_BAD_PARAM;
        }
        if (p->constraint.evaluate == nullptr) {
            return XM_BAD_PARAM;
        }
        return XM_OK;
    default:
        return XM_UNSUPPORTED;
    }
}

/// 计算约束值向量（归一后的 c）；BOUNDS / NONE 无内容
XmStatus ComputeConstraintValues(const XmOptimProblem* p, const double* x, double* c, int64_t* evals)
{
    return xm::optim::ConstraintValuesOf(p, x, c, evals);
}

} /* namespace */

extern "C" XmStatus XmOptim_ValidateProblem(const XmOptimProblem* p)
{
    return ValidateProblemCore(p);
}

extern "C" XmStatus XmOptim_ConstraintValues(const XmOptimProblem* p, const double* x, double* c,
                                             XmErrBound* err)
{
    if ((x == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = ValidateProblemCore(p);
    if (st != XM_OK) {
        return st;
    }
    if ((p->m > 0) && (c == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (!xm::optim::AllFinite(x, p->n)) {
        return XM_NUMERIC;
    }

    int64_t evals = 0;
    const XmStatus cs = ComputeConstraintValues(p, x, c, &evals);
    if (cs != XM_OK) {
        return cs;
    }
    if (p->m > 0 && !xm::optim::AllFinite(c, p->m)) {
        return XM_NUMERIC;
    }

    err->abs = std::numeric_limits<double>::infinity();
    err->rel = std::numeric_limits<double>::infinity();
    return XM_OK;
}

extern "C" XmStatus XmOptim_ConstraintViolation(const XmOptimProblem* p, const double* x,
                                                double* violation, XmErrBound* err)
{
    if ((x == nullptr) || (violation == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = ValidateProblemCore(p);
    if (st != XM_OK) {
        return st;
    }
    if (!xm::optim::AllFinite(x, p->n)) {
        return XM_NUMERIC;
    }

    double v = 0.0;
    if ((p->constraintKind == XM_CONSTR_LINEAR) || (p->constraintKind == XM_CONSTR_GENERAL)) {
        /* 约束值向量取自 Arena：分配失败 ⇒ XM_OOM（**不写 violation**，22 篇 §3.1） */
        xm::optim::TempArena arena;
        double* c = nullptr;
        const XmStatus a = arena.AllocDoubles(p->m > 0 ? p->m : 1, &c);
        if (!XM_SUCCEEDED(a)) {
            return a;
        }
        const XmStatus cs = ComputeConstraintValues(p, x, c, nullptr);
        if (cs != XM_OK) {
            return cs;
        }
        v = xm::optim::ViolationOf(p, x, c);
    } else {
        v = xm::optim::ViolationOf(p, x, nullptr);
    }

    if (!xm::optim::AllFinite(&v, 1)) {
        return XM_NUMERIC;
    }

    *violation = v;
    err->abs = std::numeric_limits<double>::infinity();
    err->rel = std::numeric_limits<double>::infinity();
    return XM_OK;
}
