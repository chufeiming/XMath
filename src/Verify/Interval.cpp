/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Interval.cpp
 *  模块:   verify（横切-V 可验证计算） / interval（区间算术）
 *  职责:   区间的代数运算与包含关系（交 / 并包络 / 包含判定）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **有向舍入的方向是本文件的全部要害**（16 篇 §4.5 第 2 条）：下界必须
 *      **向下**、上界必须**向上**舍入，否则区间会丢掉真值 ⇒ 区间算术的价值
 *      整个失效。本文件统一走 `nextafter` 的安全界（各挪一个 ULP）⇒ 宽度 <= 2 ULP
 *      且不依赖进程的舍入模式。
 *
 *      **依赖问题必须诚实登记**（16 篇 §4.5 第 1 条）：`x − x` 的区间是 `[−r, r]`
 *      而不是 `[0, 0]`。本层**不承诺**给出紧的界，只承诺"区间包含真值"——
 *      调用方若把区间当精确答案用，那是他误读了契约，不是本层的缺陷。
 *
 *      **空区间用显式标志表达**（16 篇 §4.5 第 4 条）：交集为空时**不写** `out`，
 *      而是把 `res->empty` 置 1 ⇒ 杜绝"用 `lo > hi` 隐式表达空集"这种把空集与
 *      非法数据混为一谈的写法。
 *------------------------------------------------------------------------------
 *  依赖:   verify/interval（公共契约面）、verify/internal/verifycommon（层内内核）
 *  导出:   XmVerify_IntervalAdd、XmVerify_IntervalSub、XmVerify_IntervalMul、
 *          XmVerify_IntervalDiv、XmVerify_IntervalContains、
 *          XmVerify_IntervalIntersect、XmVerify_IntervalHull
 *  不变量: ① 失败路径不写 out / res 的任何字段；
 *          ② 成功路径 out->lo <= out->hi 且结果区间包含真值；
 *          ③ res->empty == 1 ⇒ out 未被写入
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-24  rev2  `XmVerify_IntervalContains` 成功路径补写 `rel->cert`
 *                   （恒为 `XM_CERT_EXACT`）：事由 = 03 篇 §8 范式 1 第 3 条把
 *                   "区间判定"点名为必须带 `XmCert` 的判定类，范式 9 条件①禁止
 *                   用复合出参规避；依据 = 契约审计 V1-005 + 负责人裁定。
 *                   `reserved` 由 6 字节改 2 字节（配合公共头的字段插入，保住
 *                   `sizeof`=32 与 `offsetof(err)`=16）。
 *============================================================================*/
#include "XMath/Verify/Interval.h"

#include "Verify/Internal/XmI_VerifyCommon.h"

#include <cmath>
#include <limits>

namespace {

using xm::verify::CertResultOk;
using xm::verify::ClassifyInterval;
using xm::verify::IntervalOk;
using xm::verify::Iv;
using xm::verify::IvAdd;
using xm::verify::IvDiv;
using xm::verify::IvMul;
using xm::verify::IvSub;
using xm::verify::WriteCertResult;

/* ★ **实现侧的布局钉死**（与公共头 `Interval.h` 的断言同源，23 篇 §4 纪律 2）：
 *   `XmIntervalRelation` 的 `cert` 是**插进去**的字段 ⇒ "布局仍与改前逐位一致"
 *   这件事必须在**实现 TU 里再钉一次** —— 公共头的断言只覆盖"包含该头的编译单元"，
 *   实现 TU 的断言覆盖"真正写这个结构体的代码" ⇒ 两处任一被绕过，另一处仍会拦。
 *   旧基线实测：`sizeof`=32、`err`@16（改后必须逐位相同）。 */
static_assert(sizeof(XmIntervalRelation) == 32,
              "XmIntervalRelation: sizeof 必须是 32（ABI 冻结项；改动即破坏 ABI 基线）");
static_assert(offsetof(XmIntervalRelation, err) == 16,
              "XmIntervalRelation: offsetof(err) 必须是 16（ABI 冻结项；改动即破坏 ABI 基线）");
static_assert(offsetof(XmIntervalRelation, cert) == 8,
              "XmIntervalRelation: offsetof(cert) 必须是 8（布局冻结项）");
static_assert(offsetof(XmIntervalRelation, reserved) == 12,
              "XmIntervalRelation: offsetof(reserved) 必须是 12（布局冻结项）");

/// 区间结果写回（同时给出可判定性与半宽误差界）
/// @param[in] degraded 1 = 本次结果由兜底/退化路径产出；0 = 真包络路径产出
/// @note 本入口族（加 / 减 / 乘 / 除 / 交 / 包络）**没有兜底路径** ⇒ 一律 0
void WriteInterval(const XmInterval& iv, XmCertResult* res, uint8_t degraded)
{
    XmSign sign = XM_SIGN_ANY;
    XmCert cert = XM_CERT_INCONCLUSIVE;
    ClassifyInterval(iv, &sign, &cert);
    const double half = 0.5 * (iv.hi - iv.lo);
    WriteCertResult(res, cert, sign, 1u, 0u, 53u, half, degraded);
}

/// 不可用结果（无界 / 定义域外 / 交集为空）：XM_OK + 空结果
/// @note `degraded` 恒 0：**这不是"兜底"**——本次调用**没有产出结果**（`empty == 1`）
///       ⇒ 调用方靠 `empty` 判读，不靠 `degraded`
void WriteUnavailable(XmCertResult* res)
{
    WriteCertResult(res, XM_CERT_INCONCLUSIVE, XM_SIGN_ANY, 0u, 1u, 0u,
                    std::numeric_limits<double>::infinity(), 0u);
}

}  // namespace

extern "C" {

XmStatus XmVerify_IntervalAdd(const XmInterval* a, const XmInterval* b, XmInterval* out,
                               XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a) || !IntervalOk(b)) {
        return XM_BAD_PARAM;
    }
    const Iv r = IvAdd(Iv{a->lo, a->hi}, Iv{b->lo, b->hi});
    const XmInterval iv{r.lo, r.hi};
    *out = iv;
    WriteInterval(iv, res, 0u);
    return XM_OK;
}

XmStatus XmVerify_IntervalSub(const XmInterval* a, const XmInterval* b, XmInterval* out,
                               XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a) || !IntervalOk(b)) {
        return XM_BAD_PARAM;
    }
    const Iv r = IvSub(Iv{a->lo, a->hi}, Iv{b->lo, b->hi});
    const XmInterval iv{r.lo, r.hi};
    *out = iv;
    WriteInterval(iv, res, 0u);
    return XM_OK;
}

XmStatus XmVerify_IntervalMul(const XmInterval* a, const XmInterval* b, XmInterval* out,
                               XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a) || !IntervalOk(b)) {
        return XM_BAD_PARAM;
    }
    const Iv r = IvMul(Iv{a->lo, a->hi}, Iv{b->lo, b->hi});
    const XmInterval iv{r.lo, r.hi};
    *out = iv;
    WriteInterval(iv, res, 0u);
    return XM_OK;
}

XmStatus XmVerify_IntervalDiv(const XmInterval* a, const XmInterval* b, XmInterval* out,
                               XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a) || !IntervalOk(b)) {
        return XM_BAD_PARAM;
    }
    /* 除数含 0 ⇒ 商无界 ⇒ 不存在有限包围（16 篇 §4.5 第 3 条） */
    if ((b->lo <= 0.0) && (b->hi >= 0.0)) {
        WriteUnavailable(res);
        return XM_OK;
    }
    const Iv r = IvDiv(Iv{a->lo, a->hi}, Iv{b->lo, b->hi});
    const XmInterval iv{r.lo, r.hi};
    *out = iv;
    WriteInterval(iv, res, 0u);
    return XM_OK;
}

XmStatus XmVerify_IntervalContains(const XmInterval* outer, const XmInterval* inner,
                                   XmIntervalRelation* rel)
{
    if ((rel == nullptr) || (rel->structSize != sizeof(XmIntervalRelation))) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(outer) || !IntervalOk(inner)) {
        return XM_BAD_PARAM;
    }
    rel->contains = ((outer->lo <= inner->lo) && (inner->hi <= outer->hi)) ? 1u : 0u;
    rel->empty = ((inner->lo > outer->hi) || (outer->lo > inner->hi)) ? 1u : 0u;
    /* 可判定性：判据是**端点大小关系**的精确比较（不跨零、不含误差）⇒ 恒为 EXACT
     * （03 篇 §8 范式 1 第 3 条 + 范式 9 条件①：判定类必须带 `XmCert`）。
     * ⚠ 恒为 EXACT **不是**"随手填的默认值"：本入口**不会**返回 INCONCLUSIVE，
     *   头注释已写明"何时会返回"（此处写"不会"）⇒ 契约与实现逐条一致。 */
    rel->cert = XM_CERT_EXACT;
    rel->reserved[0] = 0u;
    rel->reserved[1] = 0u;
    rel->err.abs = 0.0;
    rel->err.rel = 0.0;
    return XM_OK;
}

XmStatus XmVerify_IntervalIntersect(const XmInterval* a, const XmInterval* b, XmInterval* out,
                                     XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a) || !IntervalOk(b)) {
        return XM_BAD_PARAM;
    }
    const double lo = (a->lo > b->lo) ? a->lo : b->lo;
    const double hi = (a->hi < b->hi) ? a->hi : b->hi;
    if (lo > hi) {
        /* 交集为空 ⇒ 显式标志（不用 lo > hi 隐式表达，16 篇 §4.5 第 4 条） */
        WriteUnavailable(res);
        return XM_OK;
    }
    const XmInterval iv{lo, hi};
    *out = iv;
    WriteInterval(iv, res, 0u);
    return XM_OK;
}

XmStatus XmVerify_IntervalHull(const XmInterval* a, const XmInterval* b, XmInterval* out,
                                XmCertResult* res)
{
    if ((out == nullptr) || !CertResultOk(res)) {
        return XM_BAD_PARAM;
    }
    if (!IntervalOk(a) || !IntervalOk(b)) {
        return XM_BAD_PARAM;
    }
    const double lo = (a->lo < b->lo) ? a->lo : b->lo;
    const double hi = (a->hi > b->hi) ? a->hi : b->hi;
    const XmInterval iv{lo, hi};
    *out = iv;
    WriteInterval(iv, res, 0u);
    return XM_OK;
}

}  // extern "C"
