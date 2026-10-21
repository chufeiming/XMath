/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ExpansionArith.cpp
 *  模块:   geometry（L10 计算几何） / internal（展开算术内核）
 *  职责:   展开的加 / 乘 / 归一（蒸馏）/ 符号 / 折叠
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **归一（蒸馏）是本层的关键一步**：把一串 double 变成**互不重叠**的展开。
 *      做法是按幅值升序排序后，从最大项开始做 2Sum 链：每一步的 2Sum 把
 *      "当前累加值 + 下一项"拆成"高半 + 低半"，低半入展开、累加值继续下降。
 *      全部 2Sum 都是**精确**的 ⇒ 展开的和**精确**等于输入之和；排序保证
 *      分量尺度递减 ⇒ 结果互不重叠 ⇒ **最大分量的符号即真值的符号**。
 *
 *      **非重叠性是"符号精确"的唯一依据**：若分量互相重叠，最大分量的符号就
 *      未必压得住其余分量之和 ⇒ 符号会错。故本层在每次归一后都做**自洽自检**
 *      （最大分量的幅值必须严格压过其余分量幅值之和）；自检不过 ⇒ 调用方
 *      **诚实不判定**（宁可报"不知道"，也不给可能错的符号）。
 *
 *      **排序必须是全序**：IEEE 比较认为 `-0.0 == +0.0`，但二者位型不同 ⇒ 用
 *      幅值相等时按**位型全序**打破平局，保证同一输入的排序结果**唯一**
 *      （14 篇 §4.6 / 03 篇 §6）。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/internal/expansion（误差自由变换原语 + 展开容器）
 *  导出:   Expansion 的成员函数、ExpansionProduct
 *  不变量: ① Normalize 之后分量互不重叠且按幅值升序；② Sign 返回展开精确和的
 *          符号；③ 容量溢出只置标志位，**不**给出错误结果
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 展开算术内核）
 *============================================================================*/
#include "Geometry/Internal/XmI_Expansion.h"
#include "Geometry/Internal/XmI_GeometryCommon.h"

#include "XMath/Core/Precision.h"

#include <algorithm>
#include <cmath>

namespace xm::geom {
namespace {

/// 幅值升序比较器；幅值相等时按位型全序打破平局 ⇒ 排序是**全序**且确定
bool LessByMagnitude(double a, double b)
{
    const double ma = std::fabs(a);
    const double mb = std::fabs(b);
    if (ma < mb) {
        return true;
    }
    if (mb < ma) {
        return false;
    }
    return TotalOrderKey(a) < TotalOrderKey(b);
}

}  // namespace

void Expansion::Clear()
{
    len_ = 0;
    overflow_ = false;
}

int Expansion::Size() const
{
    return len_;
}

const double* Expansion::Data() const
{
    return c_;
}

bool Expansion::Overflowed() const
{
    return overflow_;
}

void Expansion::SetSingle(double v)
{
    len_ = 0;
    overflow_ = false;
    PushRaw(v);
}

void Expansion::PushRaw(double v)
{
    if (len_ >= kMaxLen) {
        /* 容量溢出：**不**截断成错误结果，只置标志位 ⇒ 上层据此诚实不判定。
         * 这是"宁可报不知道，也不给可能错的符号"这条纪律在数据结构的落点。 */
        overflow_ = true;
        return;
    }
    c_[len_] = v;
    ++len_;
}

void Expansion::Normalize()
{
    if (len_ <= 1) {
        return;
    }
    /* 蒸馏（Knuth,《计算机程序设计艺术》vol.2 §4.2.2）：把一串 double 变成
     * **互不重叠**的展开。做法：维护一张按幅值**升序**的 partials 表；每来一个
     * 新分量 x，就与表里的分量逐个做 2Sum —— 误差项（低半）留在表里、高半继续
     * 往上带 ⇒ 全部分量之和**精确**不变；由于每次合并都把"更小的"留在低处，
     * 结果的分量互不重叠 ⇒ **最大分量严格压过其余分量之和** ⇒ 符号可定。
     *
     * **为什么不用"排序 + 2Sum 链"**：那条链在**强烈抵消**（判据的两大项相消、
     * 净值极小）时会把同尺度的残余分量留在展开里 ⇒ 分量互相重叠 ⇒ 最大分量
     * 压不住其余 ⇒ 符号判不出来（本层的 insphere 近共球样本正是这种情形）。
     * 蒸馏算法没有这个问题：它每次都把残余按尺度**重新安置**。 */
    double partials[Expansion::kMaxLen];
    int len = 0;
    for (int i = 0; i < len_; ++i) {
        double x = c_[i];
        int j = 0;
        for (int k = 0; k < len; ++k) {
            double y = partials[k];
            /* 幅值升序：把大的留在 x 里（交换用**位型全序**打破平局 ⇒ 确定） */
            if (LessByMagnitude(x, y)) {
                const double t = x;
                x = y;
                y = t;
            }
            double hi = 0.0;
            double lo = 0.0;
            TwoSum(x, y, &hi, &lo);
            if (!IsZeroBit(lo)) {
                partials[j] = lo;
                ++j;
            }
            x = hi;
        }
        if (IsZeroBit(x)) {
            /* 精确抵消 ⇒ 该分量对总和没有贡献 ⇒ 丢弃（不留 ±0 残渣） */
            len = j;
            continue;
        }
        if (j >= Expansion::kMaxLen) {
            /* 容量溢出：**不**截断成错误结果，只置标志位 ⇒ 上层据此诚实不判定 */
            overflow_ = true;
            return;
        }
        /* 旧的 partials 已在内层循环里**全部被消费**（折叠进 x）⇒ 只保留新算出的
         * 低半与 x；旧的尾部必须丢弃，否则同一个值会被复制。 */
        len = j;
        partials[j] = x;
        ++len;
    }
    len_ = 0;
    for (int i = 0; i < len; ++i) {
        PushRaw(partials[i]);
    }
}

void Expansion::AddTwoSum(double a, double b)
{
    double s = 0.0;
    double e = 0.0;
    TwoSum(a, b, &s, &e);
    PushRaw(s);
    PushRaw(e);
    Normalize();
}

void Expansion::AddTwoProduct(double a, double b)
{
    double p = 0.0;
    double e = 0.0;
    TwoProduct(a, b, &p, &e);
    PushRaw(p);
    PushRaw(e);
    Normalize();
}

void Expansion::AddExpansion(const Expansion& other)
{
    for (int i = 0; i < other.len_; ++i) {
        PushRaw(other.c_[i]);
    }
    Normalize();
}

void Expansion::Scale(double b)
{
    if (len_ == 0) {
        return;
    }
    double tmp[Expansion::kMaxLen];
    int n = 0;
    for (int i = 0; i < len_; ++i) {
        double p = 0.0;
        double e = 0.0;
        TwoProduct(c_[i], b, &p, &e);
        if (n + 2 > Expansion::kMaxLen) {
            overflow_ = true;
            break;
        }
        tmp[n] = p;
        tmp[n + 1] = e;
        n += 2;
    }
    len_ = 0;
    for (int i = 0; i < n; ++i) {
        PushRaw(tmp[i]);
    }
    Normalize();
}

void Expansion::Negate()
{
    for (int i = 0; i < len_; ++i) {
        c_[i] = -c_[i];
    }
}

int Expansion::Sign() const
{
    /* 互不重叠 ⇒ 幅值最大的非零分量的符号就是整个展开的符号。
     * 逐位型判零（IsZeroBit）而非浮点 ==：22 篇 §4 禁浮点相等作逻辑判断。 */
    int best = -1;
    double bestMag = 0.0;
    for (int i = 0; i < len_; ++i) {
        if (IsZeroBit(c_[i])) {
            continue;
        }
        const double mag = std::fabs(c_[i]);
        if ((best < 0) || (mag > bestMag)) {
            best = i;
            bestMag = mag;
        }
    }
    if (best < 0) {
        return 0;
    }
    return (c_[best] < 0.0) ? -1 : 1;
}

double Expansion::ToDouble() const
{
    if (len_ == 0) {
        return 0.0;
    }
    /* 分量已按幅值升序（Normalize 保证）⇒ 由小到大累加 ⇒ 折叠误差最小。 */
    double acc = 0.0;
    for (int i = 0; i < len_; ++i) {
        acc += c_[i];
    }
    return acc;
}

bool Expansion::IsConsistent() const
{
    int best = -1;
    double bestMag = 0.0;
    double restMag = 0.0;
    for (int i = 0; i < len_; ++i) {
        if (IsZeroBit(c_[i])) {
            continue;
        }
        const double mag = std::fabs(c_[i]);
        if ((best < 0) || (mag > bestMag)) {
            if (best >= 0) {
                restMag += bestMag;
            }
            best = i;
            bestMag = mag;
        } else {
            restMag += mag;
        }
    }
    if (best < 0) {
        return true;  // 全零：符号确定为零
    }
    return bestMag > restMag;
}

bool Expansion::AllFinite() const
{
    for (int i = 0; i < len_; ++i) {
        if (!Xm_IsFinite(c_[i])) {
            return false;
        }
    }
    return true;
}

void ExpansionProduct(const Expansion& a, const Expansion& b, Expansion* out)
{
    out->Clear();
    if ((a.Size() == 0) || (b.Size() == 0)) {
        return;
    }
    /* 精确乘积 = Σ_{i,j} a_i·b_j（每项用 two_product 拆成两块）⇒ 全部塞进
     * 展开后一次归一。乘积的符号由展开给出，不依赖任何近似。 */
    for (int i = 0; i < a.Size(); ++i) {
        for (int j = 0; j < b.Size(); ++j) {
            double p = 0.0;
            double e = 0.0;
            TwoProduct(a.Data()[i], b.Data()[j], &p, &e);
            out->PushRaw(p);
            out->PushRaw(e);
        }
    }
    out->Normalize();
}

void ExactCross(const Expansion& ax, const Expansion& ay, const Expansion& bx, const Expansion& by,
                Expansion* out)
{
    Expansion p1;
    Expansion p2;
    ExpansionProduct(ax, by, &p1);
    ExpansionProduct(ay, bx, &p2);
    p2.Negate();
    out->Clear();
    out->AddExpansion(p1);
    out->AddExpansion(p2);
    out->Normalize();
}

int ExactCrossSign(const Expansion& ax, const Expansion& ay, const Expansion& bx, const Expansion& by)
{
    Expansion det;
    ExactCross(ax, ay, bx, by, &det);
    if (det.Overflowed() || !det.AllFinite() || !det.IsConsistent()) {
        return 2;
    }
    return det.Sign();
}

int ExactCompare(const Expansion& a, const Expansion& b)
{
    Expansion d;
    d.Clear();
    d.AddExpansion(a);
    Expansion nb = b;
    nb.Negate();
    d.AddExpansion(nb);
    d.Normalize();
    if (d.Overflowed() || !d.AllFinite() || !d.IsConsistent()) {
        return 2;
    }
    return d.Sign();
}

}  // namespace xm::geom
