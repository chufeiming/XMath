/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestAutodiffOperator.cpp
 *  模块:   tests/Unit/Autodiff（L9 自动微分） / 算子注册表套件
 *  职责:   L9 算子注册表契约的断言：覆盖率、注册/注销/查询/列举、目录元数据、
 *          不可微点与未注册算子的失败语义
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本套件盯的是"注册表本身"**：覆盖率（`missingOps` 恒为 0）、键的唯一性、
 *      列举顺序的确定性、规则函数指针与标志的一致性、未注册算子的显式失败。
 *      数值层面的导数正确性由前向/反向两套件负责。
 *
 *      **不可微点按"导数不存在"断言**：abs(0) / max(a,a) / sqrt(0) ⇒ XM_DOMAIN
 *      ⇒ **任何路径都不得返回 0 导数**（13 篇 §6 锚点 4）。
 *
 *      **未注册算子按"显式失败"断言**：XM_AD_UNREGISTERED ⇒ **不得**改走数值差分、
 *      **不得**返回 0 导数（13 篇 §4.4：这是 AD 最危险的缺陷）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Autodiff/Registry.h、XMath/Core/Status.h
 *  导出:   XmTest_AutodiffOperator_Run
 *  不变量: 套件返回 0 ⇒ 全部断言通过；返回非 0 ⇒ 至少一条断言失败
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-23  rev2  填入真实断言（注册表契约面）
 *      2026-10-24  rev3  **套件返回值改为 `c.Report(...)`**（本文件盒式头"不变量"
 *                       自称的「套件返回 0 ⇒ 全部断言通过」此前**未被兑现**：原为
 *                       `c.Report(...); return 0;` ⇒ 断言失败时进程仍返回 0 ⇒
 *                       ctest 判绿 ⇒ 回归不可机读 ⇒ 改为仓内通用写法
 *                       `return c.Report(...)`（与 Verify / Stats / Symbolic 等
 *                       族同款）⇒ **只改套件收尾，不改任何断言**。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Autodiff/Registry.h"

#include <cstring>

extern "C" int XmTest_AutodiffOperator_Run(void);

namespace {

// NOTE: **本套件不构造「超出枚举取值域」的算子标识**。
// 原因（实测，非推测）：`XmAdOp` 是无固定底层类型的枚举，取值域 = 0..38 ⇒ 值 99 **不在
// 取值域内** ⇒ ① memcpy 构造它之后**按枚举类型读取**是 UB；② 更关键的是**按值传给
// `XmAdOp` 参数时的那次拷贝**本身就是一次枚举类型化读取 ⇒ UBSan 的 `-fsanitize=enum`
// 当场判红 `load of value 99, which is not a valid value for type 'XmAdOp'` 并中止进程。
// ⇒ 在**冻结的枚举型 ABI** 下，「算子号超出枚举取值域 ⇒ BAD_PARAM」这条**防御性**检查
// **不可测**（库侧已按 21 篇手法 ② 走字节读取硬化，见 src/Autodiff/Graph.cpp 的
// `AdOpValid`）；可测的等价契约「算子号非法 ⇒ BAD_PARAM」由**枚举内的合法哨兵**
// `XM_AD_OP_UNKNOWN` 承载（本套件已逐入口覆盖）。
// ⇒ 处置与上报见 txt/XMath/13_L9自动微分设计.md 的 §7.4（未覆盖）与 §7.6（上报项）。

/// 造一条"什么规则都不提供"的规则（注册必须被拒）
XmAdRule EmptyRule(XmAdOp op, XmAdTier tier)
{
    XmAdRule r{};
    r.structSize = static_cast<uint32_t>(sizeof(XmAdRule));
    r.op = op;
    r.tier = tier;
    r.hasValue = 0u;
    r.hasForward = 0u;
    r.hasReverse = 0u;
    r.branchSensitive = 0u;
    r.nondiffAtZero = 0u;
    r.reserved[0] = 0u;
    r.reserved[1] = 0u;
    r.reserved[2] = 0u;
    r.value = nullptr;
    r.forward = nullptr;
    r.reverse = nullptr;
    r.nondiffNote = nullptr;
    return r;
}

} /* namespace */

extern "C" int XmTest_AutodiffOperator_Run(void)
{
    xmt::Case c;

    /* ── 1. 注册表生命周期与覆盖率 ─────────────────────────────────────── */
    XmAdRegistry* reg = nullptr;
    c.Status(XmAutodiff_CreateRegistry(&reg), XM_OK, "CreateRegistry");
    c.Check(reg != nullptr, "CreateRegistry 给出实例");

    XmAdRegistryInfo info{};
    info.structSize = static_cast<uint32_t>(sizeof(XmAdRegistryInfo));
    c.Status(XmAutodiff_RegistryInfo(reg, &info), XM_OK, "RegistryInfo");
    /* 内建注册表必须**全覆盖**：已声明的 38 个算子（不含 XM_AD_OP_UNKNOWN）在
     * f32 与 f64 两档上均有规则 ⇒ missingOps 恒为 0（13 篇 §6 锚点 1）。 */
    c.Check(info.missingOps == 0, "missingOps == 0（注册表全覆盖）");
    c.Check(info.ruleCount == 76, "ruleCount == 76（38 算子 x 2 档）");
    c.Check(info.opCount == 38, "opCount == 38（已覆盖算子种数）");

    /* ── 2. 算子种数与目录元数据 ───────────────────────────────────────── */
    int32_t opCount = 0;
    c.Status(XmAutodiff_OpCount(&opCount), XM_OK, "OpCount");
    c.Check(opCount == 39, "OpCount == 39（含 XM_AD_OP_UNKNOWN 哨兵）");

    /* 枚举即 ABI（23 篇 §4 第 6 条：枚举值必须有用例钉死）——改值即 ABI 破坏 */
    c.Check(static_cast<int32_t>(XM_AD_OP_UNKNOWN) == 0, "算子标识是 ABI：XM_AD_OP_UNKNOWN == 0");
    c.Check(static_cast<int32_t>(XM_AD_OP_ADD) == 1, "算子标识是 ABI：XM_AD_OP_ADD == 1");
    c.Check(static_cast<int32_t>(XM_AD_OP_ERF) == 38, "算子标识是 ABI：XM_AD_OP_ERF == 38");

    XmAdOpInfo oi{};
    oi.structSize = static_cast<uint32_t>(sizeof(XmAdOpInfo));
    c.Status(XmAutodiff_OpInfo(XM_AD_OP_ADD, &oi), XM_OK, "OpInfo(ADD)");
    c.Check(oi.argcMin == 2 && oi.argcMax == 2, "ADD 的元数区间是 [2,2]");
    c.Check(oi.status == XM_AD_OP_STATUS_EXACT, "ADD 是精确闭式导数");
    c.Check(oi.layerTag != nullptr && oi.layerTag[0] == 'L', "ADD 的所属层标签非空");

    c.Status(XmAutodiff_OpInfo(XM_AD_OP_SUM, &oi), XM_OK, "OpInfo(SUM)");
    c.Check(oi.argcMin == 1 && oi.argcMax == -1, "SUM 的元数区间是 [1,-1]（变元）");

    c.Status(XmAutodiff_OpInfo(XM_AD_OP_ERF, &oi), XM_OK, "OpInfo(ERF)");
    c.Check(oi.layerTag != nullptr && std::strcmp(oi.layerTag, "L7") == 0, "ERF 归属 L7");
    c.Check(oi.coverageKeys != nullptr && std::strcmp(oi.coverageKeys, "Erf") == 0,
            "ERF 的覆盖率对账键是 Erf（L7 的真实入口名后缀）");

    c.Status(XmAutodiff_OpInfo(XM_AD_OP_BESSEL, &oi), XM_OK, "OpInfo(BESSEL)");
    c.Check(oi.coverageKeys != nullptr && std::strstr(oi.coverageKeys, "BesselJ") != nullptr,
            "BESSEL 的对账键含 BesselJ");
    c.Check(oi.coverageKeys != nullptr && std::strstr(oi.coverageKeys, "BesselY") != nullptr,
            "BESSEL 的对账键含 BesselY");

    c.Status(XmAutodiff_OpInfo(XM_AD_OP_LU, &oi), XM_OK, "OpInfo(LU)");
    c.Check(oi.status == XM_AD_OP_STATUS_UNSUPPORTED, "LU 在本构型不支持求导");
    c.Check(oi.branchSensitive != 0u, "LU 是分支敏感算子（主元选择）");

    c.Status(XmAutodiff_OpInfo(XM_AD_OP_ABS, &oi), XM_OK, "OpInfo(ABS)");
    c.Check(oi.nondiffAtZero != 0u, "ABS 有不可微点");
    c.Check(oi.nondiffNote != nullptr && oi.nondiffNote[0] != '\0', "ABS 登记了不可微点说明");

    /* 目录的负路径 */
    XmAdOpInfo badInfo{};
    badInfo.structSize = static_cast<uint32_t>(sizeof(XmAdOpInfo));
    c.Status(XmAutodiff_OpInfo(XM_AD_OP_UNKNOWN, &badInfo), XM_BAD_PARAM,
             "OpInfo(XM_AD_OP_UNKNOWN) ⇒ BAD_PARAM（哨兵不是算子）");
    badInfo.structSize = 3u;
    c.Status(XmAutodiff_OpInfo(XM_AD_OP_ADD, &badInfo), XM_BAD_PARAM,
             "OpInfo(structSize 不匹配) ⇒ BAD_PARAM");
    c.Status(XmAutodiff_OpInfo(XM_AD_OP_ADD, nullptr), XM_BAD_PARAM, "OpInfo(out=NULL) ⇒ BAD_PARAM");
    c.Status(XmAutodiff_OpCount(nullptr), XM_BAD_PARAM, "OpCount(out=NULL) ⇒ BAD_PARAM");

    /* ── 3. 查询规则 ───────────────────────────────────────────────────── */
    XmAdRule q{};
    q.structSize = static_cast<uint32_t>(sizeof(XmAdRule));
    c.Status(XmAutodiff_QueryRule(reg, XM_AD_OP_ADD, XM_AD_TIER_F64, &q), XM_OK, "QueryRule(ADD,F64)");
    c.Check(q.hasValue != 0u && q.hasForward != 0u && q.hasReverse != 0u,
            "ADD 在 f64 档上三条规则齐备");
    c.Check(q.value != nullptr && q.forward != nullptr && q.reverse != nullptr,
            "ADD 的三个函数指针与标志一致");

    q.structSize = static_cast<uint32_t>(sizeof(XmAdRule));
    c.Status(XmAutodiff_QueryRule(reg, XM_AD_OP_ADD, XM_AD_TIER_F32, &q), XM_OK, "QueryRule(ADD,F32)");
    c.Check(q.tier == XM_AD_TIER_F32, "查询返回的档位是 F32");

    q.structSize = static_cast<uint32_t>(sizeof(XmAdRule));
    c.Status(XmAutodiff_QueryRule(reg, XM_AD_OP_UNKNOWN, XM_AD_TIER_F64, &q), XM_BAD_PARAM,
             "QueryRule(XM_AD_OP_UNKNOWN) ⇒ BAD_PARAM");
    q.structSize = 7u;
    c.Status(XmAutodiff_QueryRule(reg, XM_AD_OP_ADD, XM_AD_TIER_F64, &q), XM_BAD_PARAM,
             "QueryRule(structSize 不匹配) ⇒ BAD_PARAM");
    c.Status(XmAutodiff_QueryRule(nullptr, XM_AD_OP_ADD, XM_AD_TIER_F64, &q), XM_BAD_PARAM,
             "QueryRule(reg=NULL) ⇒ BAD_PARAM");

    /* ── 4. 规则函数的直接调用（含不可微点的显式失败） ─────────────────── */
    {
        XmAdRule add{};
        add.structSize = static_cast<uint32_t>(sizeof(XmAdRule));
        c.Status(XmAutodiff_QueryRule(reg, XM_AD_OP_ADD, XM_AD_TIER_F64, &add), XM_OK, "取 ADD 规则");
        const double primal[2] = {2.0, 3.0};
        double value = 0.0;
        c.Status(add.value(XM_AD_OP_ADD, 2, primal, &value, nullptr), XM_OK, "ADD 的值规则");
        c.Check(value == 5.0, "ADD(2,3) == 5");
        double tang[2] = {1.0, 0.0};
        double tout = 0.0;
        c.Status(add.forward(XM_AD_OP_ADD, 2, primal, tang, &tout, nullptr), XM_OK, "ADD 的前向规则");
        c.Check(tout == 1.0, "d/dx (x+y) = 1（切向量 (1,0)）");
        double accum[2] = {0.0, 0.0};
        const double adjOut = 1.0;
        c.Status(add.reverse(XM_AD_OP_ADD, 2, primal, &adjOut, accum, nullptr), XM_OK, "ADD 的反向规则");
        c.Check(accum[0] == 1.0 && accum[1] == 1.0, "d/dx (x+y) = 1 = d/dy (x+y)");
    }
    {
        /* 不可微点：abs(0) ⇒ 导数不存在 ⇒ XM_DOMAIN，**不得**返回 0 导数 */
        XmAdRule absRule{};
        absRule.structSize = static_cast<uint32_t>(sizeof(XmAdRule));
        c.Status(XmAutodiff_QueryRule(reg, XM_AD_OP_ABS, XM_AD_TIER_F64, &absRule), XM_OK, "取 ABS 规则");
        const double primal[1] = {0.0};
        double tang[1] = {1.0};
        double tout = 0.0;
        c.Status(absRule.forward(XM_AD_OP_ABS, 1, primal, tang, &tout, nullptr), XM_DOMAIN,
                 "abs(0) 的前向规则 ⇒ XM_DOMAIN（导数不存在）");
        double accum[1] = {0.0};
        const double adjOut = 1.0;
        c.Status(absRule.reverse(XM_AD_OP_ABS, 1, primal, &adjOut, accum, nullptr), XM_DOMAIN,
                 "abs(0) 的反向规则 ⇒ XM_DOMAIN（不得用子梯度顶替）");
    }
    {
        /* max(a,a) 与 sqrt(0) 同样是不可微点 */
        XmAdRule r{};
        r.structSize = static_cast<uint32_t>(sizeof(XmAdRule));
        c.Status(XmAutodiff_QueryRule(reg, XM_AD_OP_MAX, XM_AD_TIER_F64, &r), XM_OK, "取 MAX 规则");
        const double primal[2] = {1.0, 1.0};
        double tang[2] = {1.0, 0.0};
        double tout = 0.0;
        c.Status(r.forward(XM_AD_OP_MAX, 2, primal, tang, &tout, nullptr), XM_DOMAIN,
                 "max(a,a) 的前向规则 ⇒ XM_DOMAIN");
        c.Status(XmAutodiff_QueryRule(reg, XM_AD_OP_SQRT, XM_AD_TIER_F64, &r), XM_OK, "取 SQRT 规则");
        const double sp[1] = {0.0};
        const double st[1] = {1.0};
        c.Status(r.forward(XM_AD_OP_SQRT, 1, sp, st, &tout, nullptr), XM_DOMAIN,
                 "sqrt(0) 的前向规则 ⇒ XM_DOMAIN");
    }
    {
        /* 本构型不支持的算子：规则**已登记**（覆盖率不缺），但求值判不支持 */
        XmAdRule r{};
        r.structSize = static_cast<uint32_t>(sizeof(XmAdRule));
        c.Status(XmAutodiff_QueryRule(reg, XM_AD_OP_MATMUL, XM_AD_TIER_F64, &r), XM_OK,
                 "MATMUL 的规则已登记（覆盖率不缺）");
        const double primal[1] = {1.0};
        double value = 0.0;
        c.Status(r.value(XM_AD_OP_MATMUL, 1, primal, &value, nullptr), XM_UNSUPPORTED,
                 "MATMUL 的求值 ⇒ XM_UNSUPPORTED（未编进来 ≠ 算错）");
    }

    /* ── 5. 注册 / 注销的契约 ──────────────────────────────────────────── */
    {
        /* 重复注册同键 ⇒ 不允许覆盖 */
        XmAdRule dup = EmptyRule(XM_AD_OP_ADD, XM_AD_TIER_F64);
        dup.hasValue = 1u;
        dup.value = nullptr; /* 标志与指针不一致 ⇒ 先被 BAD_PARAM 拦下 */
        c.Status(XmAutodiff_RegisterRule(reg, &dup, nullptr), XM_BAD_PARAM,
                 "注册时标志与函数指针不一致 ⇒ BAD_PARAM");
    }
    {
        /* 全 0 标志的注册被拒 */
        XmAdRule empty = EmptyRule(XM_AD_OP_ADD, XM_AD_TIER_F64);
        c.Status(XmAutodiff_RegisterRule(reg, &empty, nullptr), XM_BAD_PARAM,
                 "三条规则全 0 的注册 ⇒ BAD_PARAM");
    }
    {
        XmAdRule bad = EmptyRule(XM_AD_OP_UNKNOWN, XM_AD_TIER_F64);
        bad.hasValue = 1u;
        c.Status(XmAutodiff_RegisterRule(reg, &bad, nullptr), XM_BAD_PARAM,
                 "注册 XM_AD_OP_UNKNOWN ⇒ BAD_PARAM（哨兵不得入表）");
    }
    {
        XmAdRule bad = EmptyRule(XM_AD_OP_ADD, XM_AD_TIER_F64);
        bad.structSize = 5u;
        bad.hasValue = 1u;
        c.Status(XmAutodiff_RegisterRule(reg, &bad, nullptr), XM_BAD_PARAM,
                 "注册时 structSize 不匹配 ⇒ BAD_PARAM");
    }
    c.Status(XmAutodiff_RegisterRule(nullptr, nullptr, nullptr), XM_BAD_PARAM,
             "RegisterRule(reg=NULL) ⇒ BAD_PARAM");
    {
        /* 注销一个不存在的键 */
        c.Status(XmAutodiff_UnregisterRule(reg, XM_AD_OP_ADD, XM_AD_TIER_F32), XM_OK,
                 "注销 ADD 的 F32 规则");
        c.Status(XmAutodiff_UnregisterRule(reg, XM_AD_OP_ADD, XM_AD_TIER_F32), XM_INVALID_STATE,
                 "重复注销 ⇒ XM_INVALID_STATE");
        XmAdRule q2{};
        q2.structSize = static_cast<uint32_t>(sizeof(XmAdRule));
        c.Status(XmAutodiff_QueryRule(reg, XM_AD_OP_ADD, XM_AD_TIER_F32, &q2), XM_INVALID_STATE,
                 "注销后查询 ⇒ XM_INVALID_STATE（该键已无规则）");
        XmAdRegistryInfo after{};
        after.structSize = static_cast<uint32_t>(sizeof(XmAdRegistryInfo));
        c.Status(XmAutodiff_RegistryInfo(reg, &after), XM_OK, "注销后刷新覆盖率");
        c.Check(after.ruleCount == 75, "注销后 ruleCount == 75");
        c.Check(after.missingOps == 0, "注销一个**档**不产生缺口（另一档仍有规则）");
        c.Status(XmAutodiff_UnregisterRule(reg, XM_AD_OP_UNKNOWN, XM_AD_TIER_F64), XM_BAD_PARAM,
                 "注销 XM_AD_OP_UNKNOWN ⇒ BAD_PARAM");
    }

    /* ── 6. 列举（两段式 + 顺序确定性） ────────────────────────────────── */
    {
        int32_t need = 0;
        c.Status(XmAutodiff_ListRules(reg, nullptr, 0, &need), XM_OVERFLOW,
                 "ListRules 容量不足 ⇒ XM_OVERFLOW");
        c.Check(need == 75, "ListRules 写出需求数（当前规则条数）");

        XmAdRule buf[128]{};
        int32_t got = 0;
        c.Status(XmAutodiff_ListRules(reg, buf, 128, &got), XM_OK, "ListRules 容量充足");
        c.Check(got == 75, "ListRules 写出的条数与需求数一致");
        bool sorted = true;
        for (int32_t i = 1; i < got; ++i) {
            const int32_t prevOp = static_cast<int32_t>(buf[i - 1].op);
            const int32_t curOp = static_cast<int32_t>(buf[i].op);
            const int32_t prevTier = static_cast<int32_t>(buf[i - 1].tier);
            const int32_t curTier = static_cast<int32_t>(buf[i].tier);
            if ((curOp < prevOp) || ((curOp == prevOp) && (curTier <= prevTier))) {
                sorted = false;
                break;
            }
        }
        c.Check(sorted, "列举顺序是「算子升序 x 档升序」（逐位可复现）");

        /* 同样的注册表再列一次 ⇒ 逐条相同（顺序确定性） */
        XmAdRule buf2[128]{};
        int32_t got2 = 0;
        c.Status(XmAutodiff_ListRules(reg, buf2, 128, &got2), XM_OK, "再次列举");
        bool same = (got2 == got);
        for (int32_t i = 0; same && (i < got); ++i) {
            if ((buf[i].op != buf2[i].op) || (buf[i].tier != buf2[i].tier)) {
                same = false;
            }
        }
        c.Check(same, "两次列举逐条一致（顺序确定）");

        c.Status(XmAutodiff_ListRules(reg, buf, -1, &got), XM_BAD_PARAM,
                 "ListRules(cap<0) ⇒ BAD_PARAM");
        c.Status(XmAutodiff_ListRules(reg, buf, 128, nullptr), XM_BAD_PARAM,
                 "ListRules(count=NULL) ⇒ BAD_PARAM");
    }

    c.Status(XmAutodiff_DestroyRegistry(reg), XM_OK, "DestroyRegistry");
    c.Status(XmAutodiff_DestroyRegistry(nullptr), XM_BAD_PARAM, "DestroyRegistry(NULL) ⇒ BAD_PARAM");

    return c.Report("AutodiffOperator");
}
