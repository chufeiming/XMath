/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgContract.cpp
 *  模块:   tests/Unit/Linalg/Contract（契约与失败语义）
 *  职责:   精度与契约的验收锚点 19–23、24、25、26：必填出参、选项版本化、精度档、
 *          NaN/Inf 的可区分、特征值路径的留桩边界、跨构型逐位一致与误差界口径、
 *          超范围拒绝
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **锚点 19 的"不写出参"用哨兵值观察**：把出参缓冲预填成不可能自然出现的
 *      有限值，失败后逐个比对 ⇒ "失败不写出参"从约定变成可判定事实。
 *
 *      **锚点 20 的"更大的 structSize"用可观察后果验证**：实现不因更大的
 *      structSize 拒绝（不返回坏参数）、结果与标准尺寸逐位相同、保留字节不被
 *      写 ⇒ 三者合起来说明"按已知字段读取、忽略尾部未知字段"。
 *
 *      **锚点 22 的两种失败必须可区分**：入参含 NaN ⇒ 坏参数（调用方的数据
 *      坏了）；运算中产生非有限值 ⇒ 数值失效（03 篇 §5.1）。
 *
 *      **锚点 23：三条特征值入口均已实现** ⇒ 容量查询、实对称入口、非对称入口都改为
 *      「必须成功」的断言（非对称入口的**签名**已改：第三形参 = `XmLinalgNonsymResult*`，
 *      由 D-73 裁定授权：原入口是骨架期恒返 `XM_NOT_IMPLEMENTED` 的桩 ⇒ 改签名
 *      **不是**破坏已冻结的可用契约，符合 23 篇「接口先行」；契约变更已在该锚点处
 *      逐条登记，01 篇 §9 第 9 条）。
 *
 *      **锚点 24/25 的跨构型比对用"位级摘要 + 记录文件"**：两种构型的可执行文件
 *      各算一份分解结果的位级摘要（FNV-1a，喂入的是 double 的**原始位**）与两个
 *      误差界的位模式，写进记录文件；后跑的构型读入先跑的构型的记录 ⇒ 逐位相同
 *      落成"摘要相等"的可判定断言。角色（OFF/ON）随记录与结果一同传递 ⇒ 锚点 25
 *      的方向（OFF 的口径不宽于 ON）不会因执行顺序而反转。未设置参照记录时只跑
 *      本构型的自洽检查并打印 SKIPPED，**不冒充**跨构型结论。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h、Unit/Linalg/LinalgTestUtil.h、
 *          Linalg 公共头
 *  导出:   XmTest_LinalgContract_Run
 *  不变量: 本套件全绿 ⇒ 契约类失败语义全部可区分、选项版本化生效、
 *          三条特征值入口均已实现、超范围请求恒被拒
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev7  锚点 22 **补充**：为三条**求解**入口（`XmLinalg_TriSolve` /
 *                      `XmLinalg_BandLuSolve` / `XmLinalg_BandLuNoPivotSolve`）补
 *                      「运算中产生非有限值 ⇒ `XM_NUMERIC`」的断言块（W-R12-RVF-L3）：
 *                      这三条入口的公共头**早已声明** `XM_NUMERIC`、07 篇 §6 锚点 22
 *                      是**层内契约**，但实现侧此前**无守卫** ⇒ 契约未被兑现 ⇒ 实现侧
 *                      补守卫（07 篇 §9.5）⇒ 本块把该守卫钉成可判定断言（含「失败不写
 *                      出参」的哨兵守值）。★ **只增断言**：公共面签名 / 结构体布局 /
 *                      数值行为**一字未动** ⇒ ABI 零漂移。
 *      2026-10-25  rev6  新增「视图搬运 / 条件数 / 选项校验入口的负路径」断言块：
 *                      ValidateView（行数负 / 列数负 / 步距 <= 0 / 数据空但矩阵非空）、
 *                      TransposeView（src/out 为空 / src 非法 + 互换语义与逐位对应）、
 *                      PanelView（src/out 为空 / 子块越界 + 步距与标记沿用）、
 *                      OptsValidate（version 不认识 / blockSize 越界不静默钳位）、
 *                      ConditionQuery 与 ConditionEstimate（空指针 / 非方阵 /
 *                      超范围 / 奇异 + 两段式衔接与 err.abs = +inf、cert 未认证）。
 *                      这六个入口此前在 tests/ 全树**零出现**（门禁层 1 判红）
 *                      ⇒ 其失败语义从未被断言钉住。
 *                      ★ **只增断言**：公共面签名 / 结构体布局 / 数值行为**一字未动**
 *                      ⇒ ABI 零漂移。
 *      2026-10-24  rev5  新增「视图搬运入口的误差界契约」断言块：ViewAt /
 *                      ViewToRowMajor 的 err 必填、成功恒 {0,0}、失败不写、
 *                      逐元素位模式相等（**公共面签名变更登记**，01 篇 §9 第 9 条）
 *      2026-10-24  rev4  锚点 23 再改写：非对称路径落地（D-73）⇒ 非对称入口改为
 *                      「必须成功」并给出 n 个特征值 + cert = BOUNDED；调用点的第三
 *                      形参类型随之改为 `XmLinalgNonsymResult*`（签名变更登记）
 *      2026-10-23  rev3  锚点 23 改写：实对称路径落地 ⇒ 容量查询与实对称入口改为
 *                      「必须成功」；非对称入口的留桩断言一字未动（契约变更登记）
 *      2026-10-20  rev2  追加锚点 24/25：跨构型逐位一致与误差界口径的判定机制
 *                      （位级摘要 + 记录文件 + 角色标记）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XMath/Linalg/Backend.h"
#include "XMath/Linalg/Cholesky.h"
#include "XMath/Linalg/Condition.h"
#include "XMath/Linalg/Eigen.h"
#include "XMath/Linalg/LU.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/QR.h"
#include "XMath/Linalg/Rank.h"
#include "XMath/Linalg/SVD.h"
#include "XMath/Linalg/TriSolve.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

#include "Framework/Assert.h"
#include "Framework/Case.h"
#include "Unit/Linalg/LinalgTestUtil.h"

namespace {

/// 3×3 的良态矩阵（对角占优）
void FillWellConditioned(double* a, int64_t n)
{
    for (int64_t i = 0; i < n * n; ++i) {
        a[i] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        a[(i * n) + i] = 4.0;
        if (i + 1 < n) {
            a[(i * n) + (i + 1)] = 1.0;
            a[((i + 1) * n) + i] = 1.0;
        }
    }
}

/* ── 跨构型比对的载体：位级摘要 + 摘要记录文件（锚点 24/25） ────────────── */

static_assert(sizeof(double) == sizeof(uint64_t), "双精度与 64 位无符号整数宽度须一致");

/// FNV-1a 64 位摘要的初值与质数
const uint64_t kFnvOffsetBasis = 1469598103934665603ull;
const uint64_t kFnvPrime = 1099511628211ull;

/// 把 double 的**原始位**按小端序喂进摘要（不依赖主机字节序）
uint64_t DigestDoubles(uint64_t h, const double* data, int64_t count)
{
    for (int64_t i = 0; i < count; ++i) {
        uint64_t bits = 0;
        std::memcpy(&bits, &data[i], sizeof bits);
        for (int k = 0; k < 8; ++k) {
            h ^= (bits >> (8 * k)) & 0xFFu;
            h *= kFnvPrime;
        }
    }
    return h;
}

/// 把 int64 的**原始位**按小端序喂进摘要
uint64_t DigestInt64s(uint64_t h, const int64_t* data, int64_t count)
{
    for (int64_t i = 0; i < count; ++i) {
        uint64_t bits = 0;
        std::memcpy(&bits, &data[i], sizeof bits);
        for (int k = 0; k < 8; ++k) {
            h ^= (bits >> (8 * k)) & 0xFFu;
            h *= kFnvPrime;
        }
    }
    return h;
}

/// 写出跨构型摘要记录（位级摘要 + 两个误差界的位模式 + 后端 + 角色）
bool WriteParityRecord(const char* path, uint64_t digest, double luErrAbs, double svdErrAbs,
                       int backend, const char* role)
{
    std::FILE* fp = std::fopen(path, "wb");
    if (fp == nullptr) {
        return false;
    }
    uint64_t luBits = 0;
    uint64_t svdBits = 0;
    std::memcpy(&luBits, &luErrAbs, sizeof luBits);
    std::memcpy(&svdBits, &svdErrAbs, sizeof svdBits);
    std::fprintf(fp, "digest %016llx\n", static_cast<unsigned long long>(digest));
    std::fprintf(fp, "luerr %016llx\n", static_cast<unsigned long long>(luBits));
    std::fprintf(fp, "svderr %016llx\n", static_cast<unsigned long long>(svdBits));
    std::fprintf(fp, "backend %d\n", backend);
    std::fprintf(fp, "role %s\n", role);
    std::fclose(fp);
    return true;
}

/// 读入跨构型摘要记录
bool ReadParityRecord(const char* path, uint64_t* digest, double* luErrAbs, double* svdErrAbs,
                      int* backend, char* role, size_t roleCap)
{
    std::FILE* fp = std::fopen(path, "rb");
    if (fp == nullptr) {
        return false;
    }
    char buf[256] = {0};
    const size_t got = std::fread(buf, 1, sizeof buf - 1, fp);
    std::fclose(fp);
    if (got == 0) {
        return false;
    }
    unsigned long long d = 0;
    unsigned long long lu = 0;
    unsigned long long sv = 0;
    int b = 0;
    char roleText[16] = {0};
    if (std::sscanf(buf, "digest %llx luerr %llx svderr %llx backend %d role %15s", &d, &lu, &sv, &b,
                    roleText) != 5) {
        return false;
    }
    uint64_t luBits = static_cast<uint64_t>(lu);
    uint64_t svBits = static_cast<uint64_t>(sv);
    *digest = static_cast<uint64_t>(d);
    std::memcpy(luErrAbs, &luBits, sizeof luBits);
    std::memcpy(svdErrAbs, &svBits, sizeof svBits);
    *backend = b;
    if (roleCap > 0) {
        role[0] = '\0';
        std::strncpy(role, roleText, roleCap - 1);
    }
    return true;
}

/// 两个 double 的**位模式**是否相同（位精确判准）
/// @note **为什么不用浮点 `==`**：22 篇禁把浮点相等当逻辑判断 ⇒ 哨兵比对改走
///       位模式比较（与本文件"位精确判准必须可断言"同口径）。
bool SameBits(double a, double b)
{
    uint64_t x = 0;
    uint64_t y = 0;
    std::memcpy(&x, &a, sizeof x);
    std::memcpy(&y, &b, sizeof y);
    return x == y;
}

/// 是否为 **+Inf**（误差界"不可得"的诚实出口，03 篇 §3.3）
/// @note **为什么不用浮点 `==`**：IEEE 754 下**所有有限** double 都 <= DBL_MAX
///       ⇒ `v > DBL_MAX` 与"v 是 +Inf"**完全等价**，且不是相等判断。
bool IsPositiveInf(double v)
{
    return v > std::numeric_limits<double>::max();
}

} /* namespace */

int XmTest_LinalgContract_Run(void)
{
    xmt::Case c;
    c.Reset();

    const int64_t n = 3;
    double a[9];
    FillWellConditioned(a, n);
    XmMatrixView av;
    c.Status(XmLinalg_MakeRowMajorView(a, n, n, &av), XM_OK, "输入视图构造");

    XmLinalgOpts opts = {};
    XmLinalg_OptsInit(&opts);

    /* ── 锚点 19：必填出参为空 ⇒ 坏参数，且不写其它出参 ── */
    {
        double b[3] = {1.0, 2.0, 3.0};
        double x[3] = {lt::kSentinel, lt::kSentinel, lt::kSentinel};
        XmMatrixView bv;
        XmLinalg_MakeRowMajorView(b, n, 1, &bv);
        XmMatrixView xv;
        XmLinalg_MakeRowMajorView(x, n, 1, &xv);
        const XmStatus st = XmLinalg_TriSolve(&av, &opts, 0, 0, nullptr, 0, &bv, &xv, nullptr,
                                             nullptr);
        c.Status(st, XM_BAD_PARAM, "锚点 19：三角求解的 err 为空 ⇒ 坏参数");
        c.Check(x[0] == lt::kSentinel, "锚点 19：失败不写出参（解向量保持哨兵值）");
    }
    {
        double value = lt::kSentinel;
        const XmStatus st = XmLinalg_Condition2Norm(&av, nullptr, &value, nullptr);
        c.Status(st, XM_BAD_PARAM, "锚点 19：2-范数条件数入口的 err 为空 ⇒ 坏参数");
        c.Check(value == lt::kSentinel, "锚点 19：失败不写出参（value 保持哨兵值）");
        XmErrBound err2 = {};
        const XmStatus st2 = XmLinalg_Condition2Norm(&av, nullptr, &value, &err2);
        c.Status(st2, XM_UNSUPPORTED, "锚点 19：出参齐备时 2-范数条件数显式拒绝（不冒充）");
    }

    /* ── 锚点 20：structSize 版本化 ── */
    {
        XmLinalgOpts small = {};
        XmLinalg_OptsInit(&small);
        small.structSize = static_cast<uint32_t>(sizeof(XmLinalgOpts) - 1);
        double luBuf[9];
        XmMatrixView luView;
        XmLinalg_MakeRowMajorView(luBuf, n, n, &luView);
        int64_t pivot[3];
        XmLinalgLuResult res = {};
        res.lu = luView;
        res.pivot = pivot;
        double work[1024];
        const XmStatus st = XmLinalg_LuFactor(&av, &small, work, &res);
        c.Status(st, XM_BAD_PARAM, "锚点 20：structSize 小于当前尺寸 ⇒ 坏参数");

        XmLinalgOpts big = {};
        XmLinalg_OptsInit(&big);
        big.structSize = static_cast<uint32_t>(sizeof(XmLinalgOpts) + 64);
        for (int i = 0; i < 5; ++i) {
            big.reserved[i] = 0xA5; /* 保留字节的非零图案：用来观察"不被写" */
        }
        double luBase[9];
        XmMatrixView luBaseView;
        XmLinalg_MakeRowMajorView(luBase, n, n, &luBaseView);
        int64_t pivotBase[3];
        XmLinalgLuResult baseRes = {};
        baseRes.lu = luBaseView;
        baseRes.pivot = pivotBase;
        double workBase[1024];
        c.Status(XmLinalg_LuFactor(&av, &opts, workBase, &baseRes), XM_OK,
                 "锚点 20：标准 structSize 的基准分解");
        double luBuf2[9];
        XmMatrixView luView2;
        XmLinalg_MakeRowMajorView(luBuf2, n, n, &luView2);
        int64_t pivot2[3];
        XmLinalgLuResult res2 = {};
        res2.lu = luView2;
        res2.pivot = pivot2;
        double work2[1024];
        const XmStatus st2 = XmLinalg_LuFactor(&av, &big, work2, &res2);
        c.Status(st2, XM_OK, "锚点 20：更大的 structSize 被接受（旧调用方兼容）");
        for (int i = 0; i < 5; ++i) {
            c.Check(big.reserved[i] == 0xA5, "锚点 20：保留字节不被写（只按已知字段读取）");
        }
        /* 与标准尺寸的结果逐位相同 ⇒ 尾部未知字段确实被忽略 */
        bool same = true;
        for (int64_t i = 0; i < n * n; ++i) {
            if (luBase[i] != luBuf2[i]) {
                same = false;
            }
        }
        for (int64_t i = 0; i < n; ++i) {
            if (pivotBase[i] != pivot2[i]) {
                same = false;
            }
        }
        c.Check(same, "锚点 20：更大 structSize 与标准尺寸的分解结果逐位相同");
    }

    /* ── 锚点 21：精度档镜像与入口精度档不符 ⇒ 坏参数 ── */
    {
        XmLinalgOpts wrongTier = {};
        XmLinalg_OptsInit(&wrongTier);
        wrongTier.precisionTier = XM_LINALG_TIER_F32;
        double luBuf[9];
        XmMatrixView luView;
        XmLinalg_MakeRowMajorView(luBuf, n, n, &luView);
        int64_t pivot[3];
        XmLinalgLuResult res = {};
        res.lu = luView;
        res.pivot = pivot;
        double work[1024];
        const XmStatus st = XmLinalg_LuFactor(&av, &wrongTier, work, &res);
        c.Status(st, XM_BAD_PARAM, "锚点 21：precisionTier 与入口精度档不符 ⇒ 坏参数");
    }

    /* ── 锚点 22：NaN 入参 ⇒ 坏参数；运算中产生非有限值 ⇒ 数值失效 ── */
    {
        double withNan[4] = {1.0, 0.0, 0.0, 1.0};
        withNan[1] = std::nan("");
        XmMatrixView nv;
        XmLinalg_MakeRowMajorView(withNan, 2, 2, &nv);
        double luBuf[4];
        XmMatrixView luView;
        XmLinalg_MakeRowMajorView(luBuf, 2, 2, &luView);
        int64_t pivot[2];
        XmLinalgLuResult res = {};
        res.lu = luView;
        res.pivot = pivot;
        double work[256];
        const XmStatus st = XmLinalg_LuFactor(&nv, &opts, work, &res);
        c.Status(st, XM_BAD_PARAM, "锚点 22：入参含 NaN ⇒ 坏参数");

        /* 运算中产生非有限值：输入含 ±Inf（放行），迭代里算出 NaN ⇒ 数值失效 */
        double withInf[4] = {0.0, 0.0, 0.0, 1.0};
        withInf[0] = std::numeric_limits<double>::infinity();
        XmMatrixView iv;
        XmLinalg_MakeRowMajorView(withInf, 2, 2, &iv);
        double uBuf[4];
        double vBuf[4];
        double sigma[2];
        XmMatrixView uv;
        XmLinalg_MakeRowMajorView(uBuf, 2, 2, &uv);
        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vBuf, 2, 2, &vv);
        XmLinalgSvdResult sres = {};
        sres.u = uv;
        sres.v = vv;
        sres.singularValues = sigma;
        double swork[1024];
        const XmStatus sst = XmLinalg_SvdFactor(&iv, &opts, swork, &sres);
        c.Status(sst, XM_NUMERIC, "锚点 22：运算中产生非有限值 ⇒ 数值失效（与坏参数可区分）");
    }
    /* ── 锚点 22（补充，W-R12-RVF-L3，2026-11-15）：三条**求解**入口的
     *   「运算中产生非有限值 ⇒ XM_NUMERIC」必须可判定触发，且失败不写出参 ──
     *   **为什么补这一块**：`XmLinalg_TriSolve` / `XmLinalg_BandLuSolve` /
     *   `XmLinalg_BandLuNoPivotSolve` 的公共头**早已声明** `XM_NUMERIC`，
     *   07 篇 §6 锚点 22 是**层内契约**；但实现侧此前**无守卫** ⇒ 该契约在这三条
     *   入口上**未被兑现**（W-R12-RVF-L3 的 retvallist 正向判读发现：公共头声明了
     *   实现产生不出的码）⇒ 实现侧补守卫（07 篇 §9.5）⇒ 本块把该守卫钉成断言。
     *   **样本怎么造**：入参**含 NaN** 会被 `PrecheckMatrix` 拦成 `XM_BAD_PARAM`
     *   （锚点 22 的另一半）⇒ 要触发「**运算中**」这一支，必须让 **±Inf 进得来、
     *   且运算把它变成 NaN**（inf·0 = NaN）⇒ 三条路径各用各自的最小反例。
     *   **反向断言**：失败时 x / err / residual **一个都不写**（哨兵值守值）
     *   ⇒ 失败即「无此结果」（22 篇 §3.1 通则）。 */
    {
        /* ① 三角求解：下三角 2×2，A(1,0) = +Inf ⇒ 消元项 inf·0 = NaN ⇒ 解出 NaN */
        double triA[4] = {1.0, 0.0, std::numeric_limits<double>::infinity(), 1.0};
        double triB[2] = {0.0, 1.0};
        double triX[2] = {lt::kSentinel, lt::kSentinel};
        XmMatrixView triAv;
        XmMatrixView triBv;
        XmMatrixView triXv;
        XmLinalg_MakeRowMajorView(triA, 2, 2, &triAv);
        XmLinalg_MakeRowMajorView(triB, 2, 1, &triBv);
        XmLinalg_MakeRowMajorView(triX, 2, 1, &triXv);
        XmErrBound triErr = {};
        triErr.abs = lt::kSentinel;
        triErr.rel = lt::kSentinel;
        XmLinalgResidual triRes = {};
        triRes.normInf = lt::kSentinel;
        triRes.normFrob = lt::kSentinel;
        const XmStatus triSt = XmLinalg_TriSolve(&triAv, &opts, 0, 0, nullptr, 0, &triBv,
                                                &triXv, &triErr, &triRes);
        c.Status(triSt, XM_NUMERIC,
                 "锚点 22（补充）：三角求解在运算中产生 NaN ⇒ 数值失效（不是坏参数）");
        c.Check(SameBits(triX[0], lt::kSentinel) && SameBits(triX[1], lt::kSentinel),
                "锚点 22（补充）：三角求解失败不写出参（解向量保持哨兵值）");
        c.Check(SameBits(triErr.abs, lt::kSentinel) && SameBits(triErr.rel, lt::kSentinel),
                "锚点 22（补充）：三角求解失败不写误差界");
        c.Check(SameBits(triRes.normInf, lt::kSentinel) &&
                    SameBits(triRes.normFrob, lt::kSentinel),
                "锚点 22（补充）：三角求解失败不写残差");

        /* ② 带状回代（带内主元路径）：kl=1, ku=0 ⇒ 行宽 4·kl+ku+1 = 5、带号基准
         *    2·kl+ku = 2 ⇒ 元素 A(i,j) 在 band[j][2 + i − j]（TriSolve.h 的布局约定）
         *    ⇒ A(1,0) 的乘子落在 band[0][3]、U(0,0) 在 band[0][2]、U(1,1) 在 band[7] */
        double bandBuf[10];
        for (int64_t i = 0; i < 10; ++i) {
            bandBuf[i] = 0.0;
        }
        bandBuf[0 * 5 + 3] = std::numeric_limits<double>::infinity(); /* L(1,0) = +Inf */
        bandBuf[0 * 5 + 2] = 1.0;        /* U(0,0) */
        bandBuf[1 * 5 + 2] = 1.0;        /* U(1,1) */
        XmMatrixView bandView;
        XmLinalg_MakeRowMajorView(bandBuf, 2, 5, &bandView);
        XmLinalgBandLuResult bandLu = {};
        bandLu.lu = bandView;
        bandLu.kl = 1;
        bandLu.ku = 0;
        bandLu.pivot = nullptr;
        double bandB[2] = {0.0, 1.0};
        double bandX[2] = {lt::kSentinel, lt::kSentinel};
        XmMatrixView bandBv;
        XmMatrixView bandXv;
        XmLinalg_MakeRowMajorView(bandB, 2, 1, &bandBv);
        XmLinalg_MakeRowMajorView(bandX, 2, 1, &bandXv);
        XmErrBound bandErr = {};
        bandErr.abs = lt::kSentinel;
        bandErr.rel = lt::kSentinel;
        XmLinalgResidual bandRes = {};
        bandRes.normInf = lt::kSentinel;
        bandRes.normFrob = lt::kSentinel;
        const XmStatus bandSt =
            XmLinalg_BandLuSolve(&bandLu, &bandBv, &bandXv, &bandErr, &bandRes);
        c.Status(bandSt, XM_NUMERIC,
                 "锚点 22（补充）：带状回代在运算中产生 NaN ⇒ 数值失效");
        c.Check(SameBits(bandX[0], lt::kSentinel) && SameBits(bandX[1], lt::kSentinel),
                "锚点 22（补充）：带状回代失败不写出参（解向量保持哨兵值）");
        c.Check(SameBits(bandErr.abs, lt::kSentinel) && SameBits(bandRes.normInf, lt::kSentinel),
                "锚点 22（补充）：带状回代失败不写误差界与残差");

        /* ③ 无主元带状回代：kl=1, ku=0 ⇒ 行宽 2·kl+ku+1 = 3、带号基准 kl+ku = 1
         *    ⇒ 元素 A(i,j) 在 band[j][1 + i − j]（**与带内主元路径的布局不同**）
         *    ⇒ A(1,0) 的乘子落在 band[0][2]、U(0,0) 在 band[1]、U(1,1) 在 band[4] */
        double nBandBuf[6];
        for (int64_t i = 0; i < 6; ++i) {
            nBandBuf[i] = 0.0;
        }
        nBandBuf[0 * 3 + 2] = std::numeric_limits<double>::infinity(); /* L(1,0) = +Inf */
        nBandBuf[0 * 3 + 1] = 1.0;        /* U(0,0) */
        nBandBuf[1 * 3 + 1] = 1.0;        /* U(1,1) */
        XmMatrixView nBandView;
        XmLinalg_MakeRowMajorView(nBandBuf, 2, 3, &nBandView);
        XmLinalgBandLuNoPivotResult nBandLu = {};
        nBandLu.lu = nBandView;
        nBandLu.kl = 1;
        nBandLu.ku = 0;
        double nBandB[2] = {0.0, 1.0};
        double nBandX[2] = {lt::kSentinel, lt::kSentinel};
        XmMatrixView nBandBv;
        XmMatrixView nBandXv;
        XmLinalg_MakeRowMajorView(nBandB, 2, 1, &nBandBv);
        XmLinalg_MakeRowMajorView(nBandX, 2, 1, &nBandXv);
        XmErrBound nBandErr = {};
        nBandErr.abs = lt::kSentinel;
        nBandErr.rel = lt::kSentinel;
        XmLinalgResidual nBandRes = {};
        nBandRes.normInf = lt::kSentinel;
        nBandRes.normFrob = lt::kSentinel;
        const XmStatus nBandSt =
            XmLinalg_BandLuNoPivotSolve(&nBandLu, &nBandBv, &nBandXv, &nBandErr, &nBandRes);
        c.Status(nBandSt, XM_NUMERIC,
                 "锚点 22（补充）：无主元带状回代在运算中产生 NaN ⇒ 数值失效");
        c.Check(SameBits(nBandX[0], lt::kSentinel) && SameBits(nBandX[1], lt::kSentinel),
                "锚点 22（补充）：无主元带状回代失败不写出参（解向量保持哨兵值）");
        c.Check(SameBits(nBandErr.abs, lt::kSentinel) &&
                    SameBits(nBandRes.normInf, lt::kSentinel),
                "锚点 22（补充）：无主元带状回代失败不写误差界与残差");
    }

    /* ── 锚点 23：三条特征值入口均已实现（非对称路径由 D-73 落地） ──
     * **契约变更登记**（01 篇 §9 第 9 条：改断言 = 改契约 ⇒ 显式改写并说明）：
     * 本锚点原文要求「三条特征值入口恒返回 XM_NOT_IMPLEMENTED」。R7 波次实对称
     * 路径落地后改写过一次；R9 波次非对称路径落地（D-73）后再改写一次 ⇒ 断言改为：
     * ① 容量查询与实对称入口**成功**；② 非对称入口**成功**并给出 n 个特征值
     * （第三个形参类型已改为 `XmLinalgNonsymResult*` ⇒ **公共面签名变更**，
     * 由 D-73 裁定授权：原入口是骨架期恒返 `XM_NOT_IMPLEMENTED` 的桩 ⇒ 改签名
     * **不是**破坏已冻结的可用契约，符合 23 篇「接口先行」）。
     * ⚠ 07 篇 §6 锚点 23 的正文随本波次一并改写（锚点编号与判据见 07 篇 rev5）。 */
    {
        XmLinalgQuery q = {};
        c.Status(XmLinalg_EigenQuery(&av, &q), XM_OK,
                 "锚点 23：特征值容量查询成功（实对称路径已落地）");
        c.Check(q.scalarCount == n, "锚点 23：容量查询给出特征值个数 = n");
        double vecBuf[9];
        double valBuf[3];
        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vecBuf, n, n, &vv);
        XmLinalgEigenResult eres = {};
        eres.vectors = vv;
        eres.values = valBuf;
        double work[1024];
        c.Status(XmLinalg_SymEigen(&av, work, &eres), XM_OK,
                 "锚点 23：实对称特征值入口已实现（不再是留桩）");
        c.Check(eres.valueCount == n, "锚点 23：实对称入口给出 n 个特征值");

        /* 非对称入口：签名已改（第三形参 = XmLinalgNonsymResult*） */
        double reBuf[3];
        double imBuf[3];
        XmLinalgNonsymResult nres = {};
        nres.realParts = reBuf;
        nres.imagParts = imBuf;
        nres.valueCount = -1;
        c.Status(XmLinalg_NonsymEigen(&av, work, &nres), XM_OK,
                 "锚点 23：非对称特征值入口已实现（不再是留桩）");
        c.Check(nres.valueCount == n, "锚点 23：非对称入口给出 n 个特征值");
        c.Check(nres.cert == XM_CERT_BOUNDED, "锚点 23：非对称入口 cert = XM_CERT_BOUNDED");
    }

    /* ── 锚点 26：n = 1024 超出内置覆盖范围 ⇒ 显式拒绝 ── */
    {
        double dummy[1] = {0.0};
        XmMatrixView bigv;
        XmLinalg_MakeRowMajorView(dummy, 1024, 1024, &bigv);
        XmLinalgQuery q = {};
        c.Status(XmLinalg_SvdQuery(&bigv, &opts, &q), XM_UNSUPPORTED,
                 "锚点 26：n = 1024 的 SVD 容量查询 ⇒ 不支持");
        double uBuf[1];
        double vBuf[1];
        double sigma[1];
        XmMatrixView uv;
        XmLinalg_MakeRowMajorView(uBuf, 1, 1, &uv);
        XmMatrixView vv;
        XmLinalg_MakeRowMajorView(vBuf, 1, 1, &vv);
        XmLinalgSvdResult res = {};
        res.u = uv;
        res.v = vv;
        res.singularValues = sigma;
        double work[1024];
        const XmStatus st = XmLinalg_SvdFactor(&bigv, &opts, work, &res);
        c.Check(st != XM_OK, "锚点 26：n = 1024 的 SVD 分解不得返回成功");
        c.Status(st, XM_UNSUPPORTED, "锚点 26：n = 1024 的 SVD 分解 ⇒ 不支持");
    }

    /* ── 位级可复现：同一输入两次调用逐位相同（03 篇 §6） ── */
    {
        double luBuf[9];
        double luBuf2[9];
        XmMatrixView luView;
        XmMatrixView luView2;
        XmLinalg_MakeRowMajorView(luBuf, n, n, &luView);
        XmLinalg_MakeRowMajorView(luBuf2, n, n, &luView2);
        int64_t pivot[3];
        int64_t pivot2[3];
        XmLinalgLuResult res = {};
        res.lu = luView;
        res.pivot = pivot;
        XmLinalgLuResult res2 = {};
        res2.lu = luView2;
        res2.pivot = pivot2;
        double work[1024];
        double work2[1024];
        c.Status(XmLinalg_LuFactor(&av, &opts, work, &res), XM_OK, "LU 分解（第一次）");
        c.Status(XmLinalg_LuFactor(&av, &opts, work2, &res2), XM_OK, "LU 分解（第二次）");
        bool same = true;
        for (int64_t i = 0; i < n * n; ++i) {
            if (luBuf[i] != luBuf2[i]) {
                same = false;
            }
        }
        c.Check(same, "位级可复现：同一输入两次 LU 分解逐位相同");
        c.Check(res.growthUpper == res2.growthUpper, "位级可复现：增长因子逐位相同");
        c.Check(res.rcond == res2.rcond, "位级可复现：rcond 逐位相同");
    }

    /* ── 选项默认值与查询结构默认值（契约冻结面） ── */
    {
        XmLinalgOpts def = {};
        XmLinalg_OptsInit(&def);
        c.Check(def.structSize == sizeof(XmLinalgOpts), "选项默认值：structSize = sizeof");
        c.Check(def.version == XM_LINALG_OPTS_VERSION, "选项默认值：version = 当前版本");
        c.Check(def.blockSize == 0, "选项默认值：blockSize = 0（按缓存启发式选取）");
        c.Check(def.precisionTier == XM_LINALG_TIER_F64, "选项默认值：precisionTier = f64");
        c.Check(def.pivotMode == 0, "选项默认值：pivotMode = 部分主元");
        XmLinalgQuery q = {};
        XmLinalg_QueryInit(&q);
        c.Check(q.structSize == sizeof(XmLinalgQuery), "查询默认值：structSize = sizeof");
        c.Check(q.workspaceWords == 0, "查询默认值：工作区需求清零");
    }

    /* ── 锚点 24/25：跨构型（外部后端选项关/开）的逐位一致性与误差界口径 ── */
    {
        const int64_t pn = 8;
        double pa[64];
        uint64_t seed = 0x5EED1234ull;
        lt::FillRandom(pa, pn * pn, seed, -1.0, 1.0);
        for (int64_t i = 0; i < pn; ++i) {
            pa[(i * pn) + i] += 4.0; /* 对角占优：远离奇异，摘要不被病态放大 */
        }
        XmMatrixView pav;
        c.Status(XmLinalg_MakeRowMajorView(pa, pn, pn, &pav), XM_OK, "锚点 24：构造 8×8 输入视图");

        double luBuf[64];
        XmMatrixView luView;
        c.Status(XmLinalg_MakeRowMajorView(luBuf, pn, pn, &luView), XM_OK, "锚点 24：LU 结果视图");
        int64_t pivot[8];
        XmLinalgLuResult lures = {};
        lures.lu = luView;
        lures.pivot = pivot;
        c.Status(XmLinalg_LuFactor(&pav, &opts, nullptr, &lures), XM_OK, "锚点 24：LU 分解");

        double uBuf[64];
        double vBuf[64];
        double sigma[8];
        XmMatrixView uv;
        XmMatrixView vv;
        c.Status(XmLinalg_MakeRowMajorView(uBuf, pn, pn, &uv), XM_OK, "锚点 24：SVD 左奇异向量视图");
        c.Status(XmLinalg_MakeRowMajorView(vBuf, pn, pn, &vv), XM_OK, "锚点 24：SVD 右奇异向量视图");
        XmLinalgSvdResult svdres = {};
        svdres.u = uv;
        svdres.v = vv;
        svdres.singularValues = sigma;
        c.Status(XmLinalg_SvdFactor(&pav, &opts, nullptr, &svdres), XM_OK, "锚点 24：SVD 分解");

        /* 位级摘要：把分解结果的**原始位**喂进 FNV-1a（跨构型逐位比对的载体） */
        uint64_t digest = kFnvOffsetBasis;
        digest = DigestDoubles(digest, luBuf, pn * pn);
        digest = DigestInt64s(digest, pivot, pn);
        digest = DigestDoubles(digest, sigma, pn);
        digest = DigestDoubles(digest, uBuf, pn * pn);
        digest = DigestDoubles(digest, vBuf, pn * pn);
        digest = DigestDoubles(digest, &lures.rcond, 1);
        digest = DigestDoubles(digest, &lures.growthUpper, 1);

        /* 后端查询必须报告**实际路径**：外部适配留桩 ⇒ 恒为内置（不虚报） */
        c.Check(XmLinalg_CurrentBackend() == XM_LINALG_BACKEND_BUILTIN,
                "锚点 24：后端查询报告实际路径（外部适配留桩 ⇒ 恒为内置）");
        XmLinalgBackend backend = XM_LINALG_BACKEND_EXTERNAL;
        int64_t maxDim = 0;
        c.Status(XmLinalg_BackendQuery(&backend, &maxDim), XM_OK, "锚点 24：后端查询入口");
        c.Check(backend == XmLinalg_CurrentBackend(), "锚点 24：两个后端查询口径一致");
        c.Check(maxDim == XM_LINALG_MAX_DIM_F64, "锚点 24：内置覆盖维数 = XM_LINALG_MAX_DIM_F64");

        const char* outPath = std::getenv("XM_LINALG_PARITY_OUT");
        const char* refPath = std::getenv("XM_LINALG_PARITY_REF");
        const char* roleEnv = std::getenv("XM_LINALG_PARITY_ROLE");
        const bool selfIsOn = (roleEnv != nullptr) && (std::strcmp(roleEnv, "on") == 0);
        if (outPath != nullptr) {
            c.Check(WriteParityRecord(outPath, digest, lures.err.abs, svdres.err.abs,
                                      static_cast<int>(backend), selfIsOn ? "on" : "off"),
                    "锚点 24/25：写出跨构型摘要记录");
        }
        if (refPath == nullptr) {
            std::printf("PARITY-CROSS-CONFIG: SKIPPED（未设置 XM_LINALG_PARITY_REF）\n");
        } else {
            uint64_t refDigest = 0;
            double refLuErr = 0.0;
            double refSvdErr = 0.0;
            int refBackend = -1;
            char refRole[16] = {0};
            const bool readOk = ReadParityRecord(refPath, &refDigest, &refLuErr, &refSvdErr, &refBackend,
                                                 refRole, sizeof refRole);
            c.Check(readOk, "锚点 24/25：读入参照构型的摘要记录");
            if (readOk) {
                c.Check(digest == refDigest, "锚点 24：两种构型的分解结果逐位相同（摘要相等）");
                c.Check(refBackend == static_cast<int>(backend),
                        "锚点 24：两种构型报告的后端一致（语义不随后端变化）");
                /* 锚点 25 的方向：OFF 构型的误差界口径**不宽于** ON 构型 */
                const bool refIsOff = (std::strcmp(refRole, "off") == 0);
                const double minDen = std::numeric_limits<double>::min();
                if (refIsOff && selfIsOn) {
                    const double luLimit = lures.err.abs * (1.0 + 1e-12) + minDen;
                    c.Check(refLuErr <= luLimit, "锚点 25：OFF 构型的 LU 误差界口径不宽于 ON 构型");
                    const double svdLimit = svdres.err.abs * (1.0 + 1e-12) + minDen;
                    c.Check(refSvdErr <= svdLimit, "锚点 25：OFF 构型的 SVD 误差界口径不宽于 ON 构型");
                } else if (!refIsOff && !selfIsOn) {
                    const double luLimit = refLuErr * (1.0 + 1e-12) + minDen;
                    c.Check(lures.err.abs <= luLimit, "锚点 25：OFF 构型的 LU 误差界口径不宽于 ON 构型");
                    const double svdLimit = refSvdErr * (1.0 + 1e-12) + minDen;
                    c.Check(svdres.err.abs <= svdLimit, "锚点 25：OFF 构型的 SVD 误差界口径不宽于 ON 构型");
                } else {
                    c.Check(false, "锚点 25：两侧构型角色必须分别是 OFF 与 ON");
                }
                std::printf("PARITY-CROSS-CONFIG: PASS digest=%016llx\n",
                            static_cast<unsigned long long>(digest));
            }
        }
    }

    /* ── 视图搬运入口的误差界契约（03 篇 §8 范式 1 例外形态①：有值出参 + 位精确搬运）──
     * **契约变更登记**（01 篇 §9 第 9 条：改断言 = 改契约 ⇒ 显式改写并说明）：
     * `XmLinalg_ViewAt` / `XmLinalg_ViewToRowMajor` 的**公共面签名新增**
     * `XmErrBound* err`（**必填**：传 NULL ⇒ `XM_BAD_PARAM`），成功时**恒填
     * `{0, 0}`**（位精确搬运 ⇒ 误差恒为 0，03 篇 §3.1），失败时**不写**。
     * 判准：**逐元素位模式相等**（03 篇 §8 范式 1 的"位精确判准必须可断言"）。 */
    {
        /* 源数据刻意取**不可精确表示**的值（0.1 / 1/3 / 次正规数 …）：
         * 位精确搬运必须原样搬运，**不做任何舍入** ⇒ 逐位比较才有鉴别力。 */
        double rowMajor[6] = {0.1, -0.0, 1.0 / 3.0, 1e308, -1e-308, 2.2250738585072014e-308};
        double colMajor[6] = {rowMajor[0], rowMajor[2], rowMajor[4], rowMajor[1], rowMajor[3],
                              rowMajor[5]};   /* 同一逻辑矩阵的列主序存储 */
        XmMatrixView rv;
        c.Status(XmLinalg_MakeRowMajorView(rowMajor, 3, 2, &rv), XM_OK,
                 "视图契约：构造行主序视图");
        XmMatrixView cv;
        c.Status(XmLinalg_MakeColMajorView(colMajor, 3, 2, &cv), XM_OK,
                 "视图契约：构造列主序视图");

        /* ① err 必填：传 NULL ⇒ 坏参数（03 篇 §8 范式 1 第 2 条） */
        double val = 0.0;
        c.Status(XmLinalg_ViewAt(&rv, 0, 0, &val, nullptr), XM_BAD_PARAM,
                 "视图契约：ViewAt 的 err 为空 ⇒ 坏参数");
        double dst[6] = {0.0};
        c.Status(XmLinalg_ViewToRowMajor(&rv, dst, nullptr), XM_BAD_PARAM,
                 "视图契约：ViewToRowMajor 的 err 为空 ⇒ 坏参数");

        /* ② 成功时恒填 {0, 0}；读到的元素与源**逐位相同** */
        XmErrBound err = {};
        err.abs = 123.0;   /* 预置非零：成功路径必须被覆盖 */
        err.rel = 456.0;
        c.Status(XmLinalg_ViewAt(&rv, 1, 1, &val, &err), XM_OK, "视图契约：ViewAt 成功");
        c.Check(err.abs == 0.0, "视图契约：ViewAt 成功时 err.abs 被写为 0（位精确搬运）");
        c.Check(err.rel == 0.0, "视图契约：ViewAt 成功时 err.rel 被写为 0（位精确搬运）");
        uint64_t gotBits = 0;
        uint64_t srcBits = 0;
        std::memcpy(&gotBits, &val, sizeof gotBits);
        std::memcpy(&srcBits, &rowMajor[3], sizeof srcBits);   /* 行主序视图的 (1,1) = rowMajor[3] */
        c.Check(gotBits == srcBits, "视图契约：ViewAt 读到的元素与源逐位相同（位精确搬运）");

        /* ③ 物化：目标缓冲与源**逐元素位模式相同**（03 篇 §8 的位精确判准） */
        XmErrBound err2 = {};
        err2.abs = 123.0;
        err2.rel = 456.0;
        c.Status(XmLinalg_ViewToRowMajor(&cv, dst, &err2), XM_OK,
                 "视图契约：ViewToRowMajor 成功");
        c.Check(err2.abs == 0.0, "视图契约：ViewToRowMajor 成功时 err.abs 被写为 0（位精确搬运）");
        c.Check(err2.rel == 0.0, "视图契约：ViewToRowMajor 成功时 err.rel 被写为 0（位精确搬运）");
        bool bitsEqual = true;
        for (int64_t r = 0; r < 3; ++r) {
            for (int64_t cc = 0; cc < 2; ++cc) {
                uint64_t x = 0;
                uint64_t y = 0;
                std::memcpy(&x, &rowMajor[(r * 2) + cc], sizeof x);
                std::memcpy(&y, &dst[(r * 2) + cc], sizeof y);
                if (x != y) {
                    bitsEqual = false;
                }
            }
        }
        c.Check(bitsEqual, "视图契约：物化缓冲与源逐元素位模式相同（位精确搬运）");

        /* ④ 失败不写 err：哨兵值必须原样保留（22 篇 §3.1） */
        XmErrBound err3 = {};
        err3.abs = lt::kSentinel;
        err3.rel = lt::kSentinel;
        c.Status(XmLinalg_ViewAt(&rv, 9, 0, &val, &err3), XM_BAD_PARAM,
                 "视图契约：ViewAt 下标越界 ⇒ 坏参数");
        c.Check(err3.abs == lt::kSentinel && err3.rel == lt::kSentinel,
                "视图契约：ViewAt 失败时不写 err（哨兵未被覆盖）");
        XmErrBound err4 = {};
        err4.abs = lt::kSentinel;
        err4.rel = lt::kSentinel;
        c.Status(XmLinalg_ViewToRowMajor(nullptr, dst, &err4), XM_BAD_PARAM,
                 "视图契约：ViewToRowMajor 的视图为空 ⇒ 坏参数");
        c.Check(err4.abs == lt::kSentinel && err4.rel == lt::kSentinel,
                "视图契约：ViewToRowMajor 失败时不写 err（哨兵未被覆盖）");
    }

    /* ══ 负路径：视图搬运入口、条件数入口与选项校验入口的失败语义 ══
     * **为什么必须直接断言**：这六个入口此前在 tests/ 全树**零出现**（门禁层 1
     * 判红）⇒ 它们的失败语义从未被任何断言钉住。
     * 契约出处：Matrix.h:102-139（转置 / 子块 / 校验三个视图入口的 @retval）、
     * Condition.h:58-87（两个条件数入口的 @retval）、Opts.h:127-138（选项校验的
     * @retval）。 */
    {
        /* ── 视图合法性校验（XmLinalg_ValidateView）──
         * **必须手搭非法视图**：MakeRowMajorView 会先拒掉非法参数 ⇒ 走构造入口
         * 永远到不了本入口（这正是此前"只走到成功分支"的原因）。 */
        XmMatrixView badNegRows;
        XmLinalg_MakeRowMajorView(a, n, n, &badNegRows);
        badNegRows.rows = -1;
        c.Status(XmLinalg_ValidateView(&badNegRows), XM_BAD_PARAM,
                 "视图校验：行数为负 ⇒ 坏参数");
        XmMatrixView badNegCols;
        XmLinalg_MakeRowMajorView(a, n, n, &badNegCols);
        badNegCols.cols = -1;
        c.Status(XmLinalg_ValidateView(&badNegCols), XM_BAD_PARAM,
                 "视图校验：列数为负 ⇒ 坏参数");
        XmMatrixView badRowStride;
        XmLinalg_MakeRowMajorView(a, n, n, &badRowStride);
        badRowStride.rowStride = 0;
        c.Status(XmLinalg_ValidateView(&badRowStride), XM_BAD_PARAM,
                 "视图校验：行步距 <= 0 ⇒ 坏参数");
        XmMatrixView badColStride;
        XmLinalg_MakeRowMajorView(a, n, n, &badColStride);
        badColStride.colStride = -1;
        c.Status(XmLinalg_ValidateView(&badColStride), XM_BAD_PARAM,
                 "视图校验：列步距 <= 0 ⇒ 坏参数");
        XmMatrixView badData;
        XmLinalg_MakeRowMajorView(a, n, n, &badData);
        badData.data = nullptr;
        c.Status(XmLinalg_ValidateView(&badData), XM_BAD_PARAM,
                 "视图校验：数据为空但矩阵非空 ⇒ 坏参数");
        c.Status(XmLinalg_ValidateView(nullptr), XM_BAD_PARAM,
                 "视图校验：视图为空 ⇒ 坏参数");

        /* ── 转置视图（XmLinalg_TransposeView）── */
        XmMatrixView trans;
        c.Status(XmLinalg_TransposeView(&av, &trans), XM_OK, "转置视图：构造成功");
        c.Check(trans.rows == av.cols && trans.cols == av.rows, "转置视图：rows/cols 互换");
        c.Check(trans.rowStride == av.colStride && trans.colStride == av.rowStride,
                "转置视图：rowStride/colStride 互换");
        c.Check(trans.transposed == 1, "转置视图：transposed 标记置 1");
        bool transBitsOk = true;
        for (int64_t r = 0; r < av.rows; ++r) {
            for (int64_t cc = 0; cc < av.cols; ++cc) {
                uint64_t x = 0;
                uint64_t y = 0;
                std::memcpy(&x, &a[(r * av.cols) + cc], sizeof x);
                std::memcpy(&y, &trans.data[(cc * trans.rowStride) + (r * trans.colStride)],
                            sizeof y);
                if (x != y) {
                    transBitsOk = false;
                }
            }
        }
        c.Check(transBitsOk, "转置视图：元素与源视图对应元素逐位相同（位精确搬运）");
        c.Status(XmLinalg_TransposeView(nullptr, &trans), XM_BAD_PARAM,
                 "转置视图：源视图为空 ⇒ 坏参数");
        c.Status(XmLinalg_TransposeView(&av, nullptr), XM_BAD_PARAM,
                 "转置视图：产出视图为空 ⇒ 坏参数");
        c.Status(XmLinalg_TransposeView(&badRowStride, &trans), XM_BAD_PARAM,
                 "转置视图：源视图非法（步距 <= 0）⇒ 坏参数");

        /* ── 子块视图（XmLinalg_PanelView）── */
        XmMatrixView panel;
        c.Status(XmLinalg_PanelView(&av, 1, 1, 2, 1, &panel), XM_OK, "子块视图：构造成功");
        c.Check(panel.rows == 2 && panel.cols == 1, "子块视图：尺寸 = 指定的行数×列数");
        c.Check(panel.rowStride == av.rowStride && panel.colStride == av.colStride,
                "子块视图：步距沿用源视图");
        c.Check(panel.transposed == av.transposed, "子块视图：transposed 标记沿用源视图");
        bool panelBitsOk = true;
        for (int64_t r = 0; r < panel.rows; ++r) {
            for (int64_t cc = 0; cc < panel.cols; ++cc) {
                uint64_t x = 0;
                uint64_t y = 0;
                std::memcpy(&x, &a[((1 + r) * av.cols) + (1 + cc)], sizeof x);
                std::memcpy(&y, &panel.data[(r * panel.rowStride) + (cc * panel.colStride)],
                            sizeof y);
                if (x != y) {
                    panelBitsOk = false;
                }
            }
        }
        c.Check(panelBitsOk, "子块视图：元素与源视图对应元素逐位相同");
        c.Status(XmLinalg_PanelView(nullptr, 0, 0, 1, 1, &panel), XM_BAD_PARAM,
                 "子块视图：源视图为空 ⇒ 坏参数");
        c.Status(XmLinalg_PanelView(&av, 0, 0, 1, 1, nullptr), XM_BAD_PARAM,
                 "子块视图：产出视图为空 ⇒ 坏参数");
        c.Status(XmLinalg_PanelView(&av, 0, 0, n + 1, 1, &panel), XM_BAD_PARAM,
                 "子块视图：子块越界（行方向）⇒ 坏参数");
        c.Status(XmLinalg_PanelView(&av, 0, 0, 1, n + 1, &panel), XM_BAD_PARAM,
                 "子块视图：子块越界（列方向）⇒ 坏参数");

        /* ── 选项校验（XmLinalg_OptsValidate）──
         * **为什么必须直接断言**：此前只经由 LuFactor → PrecheckMatrix →
         * OptsValidate **间接**走到（门禁整词口径看不见该标识符）⇒ structSize
         * 与 precisionTier 两条被间接钉住，但 **version 不认识** 与
         * **blockSize 越界不静默钳位** 两条从未被直接钉住。 */
        XmLinalgOpts badVersion = {};
        XmLinalg_OptsInit(&badVersion);
        badVersion.version = XM_LINALG_OPTS_VERSION + 1u;
        c.Status(XmLinalg_OptsValidate(&badVersion, n, n), XM_BAD_PARAM,
                 "选项校验：不认识的 version ⇒ 坏参数");
        XmLinalgOpts badBlock = {};
        XmLinalg_OptsInit(&badBlock);
        badBlock.blockSize = n + 1;   /* 越界：上限是 min(rows, cols) = n */
        c.Status(XmLinalg_OptsValidate(&badBlock, n, n), XM_BAD_PARAM,
                 "选项校验：blockSize 越界 ⇒ 坏参数（不静默钳位）");
        c.Status(XmLinalg_OptsValidate(&opts, n, n), XM_OK, "选项校验：默认选项合法");

        /* ── 条件数容量查询（XmLinalg_ConditionQuery）── */
        XmLinalgQuery cq = {};
        c.Status(XmLinalg_ConditionQuery(&av, &opts, &cq), XM_OK, "条件数容量查询：成功");
        c.Check(cq.scalarCount == 3, "条件数容量查询：标量出参个数 = 3");
        c.Status(XmLinalg_ConditionQuery(nullptr, &opts, &cq), XM_BAD_PARAM,
                 "条件数容量查询：矩阵视图为空 ⇒ 坏参数");
        c.Status(XmLinalg_ConditionQuery(&av, &opts, nullptr), XM_BAD_PARAM,
                 "条件数容量查询：查询结构为空 ⇒ 坏参数");
        double rect2[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        XmMatrixView rect2v;
        XmLinalg_MakeRowMajorView(rect2, 2, 3, &rect2v);
        c.Status(XmLinalg_ConditionQuery(&rect2v, &opts, &cq), XM_BAD_PARAM,
                 "条件数容量查询：非方阵 ⇒ 坏参数");
        double bigDummy2[1] = {0.0};
        XmMatrixView big2v;
        XmLinalg_MakeRowMajorView(bigDummy2, 1024, 1024, &big2v);
        c.Status(XmLinalg_ConditionQuery(&big2v, &opts, &cq), XM_UNSUPPORTED,
                 "条件数容量查询：n = 1024 超出内置覆盖范围 ⇒ 不支持");

        /* 两段式衔接：q 报出的工作区被随后的 ConditionEstimate 真实消费 */
        double condWork[27];   /* = cq.workspaceWords = 2·n² + 3·n（n = 3） */
        c.Check(cq.workspaceWords == static_cast<int64_t>(sizeof condWork / sizeof condWork[0]),
                "条件数容量查询：工作区需求 = 2·n² + 3·n（与测试缓冲的容量对齐）");
        XmLinalgCondResult condRes = {};
        condRes.rcond = 0.0;
        condRes.condEstimate = 0.0;
        condRes.err.abs = 0.0;
        condRes.err.rel = 0.0;
        condRes.cert = XM_CERT_EXACT;
        c.Status(XmLinalg_ConditionEstimate(&av, &opts, condWork, &condRes), XM_OK,
                 "条件数估计：按 q 报出的工作区被 ConditionEstimate 真实消费");
        /* 行为契约：err.abs 恒为 +inf（条件数只给估计，不给上界）、cert 恒为未认证 */
        c.Check(IsPositiveInf(condRes.err.abs),
                "条件数估计：err.abs 恒为 +inf（条件数只给估计，不给上界）");
        c.Check(condRes.cert == XM_CERT_UNVERIFIED,
                "条件数估计：cert 恒为 XM_CERT_UNVERIFIED（无可认证依据）");

        /* ── 条件数估计（XmLinalg_ConditionEstimate）的负路径 ── */
        c.Status(XmLinalg_ConditionEstimate(&av, &opts, condWork, nullptr), XM_BAD_PARAM,
                 "条件数估计：结果结构为空 ⇒ 坏参数");
        c.Status(XmLinalg_ConditionEstimate(nullptr, &opts, condWork, &condRes), XM_BAD_PARAM,
                 "条件数估计：矩阵视图为空 ⇒ 坏参数");
        c.Status(XmLinalg_ConditionEstimate(&rect2v, &opts, condWork, &condRes), XM_BAD_PARAM,
                 "条件数估计：非方阵 ⇒ 坏参数");
        c.Status(XmLinalg_ConditionEstimate(&big2v, &opts, condWork, &condRes), XM_UNSUPPORTED,
                 "条件数估计：n = 1024 超出内置覆盖范围 ⇒ 不支持");
        /* 失败不写出参（22 篇 §3.1）：结果结构预置哨兵 ⇒ 失败后原样保留 */
        XmLinalgCondResult condSent = {};
        condSent.rcond = lt::kSentinel;
        condSent.condEstimate = lt::kSentinel;
        condSent.err.abs = lt::kSentinel;
        condSent.err.rel = lt::kSentinel;
        condSent.cert = XM_CERT_EXACT;
        double sing2[4] = {1.0, 1.0, 1.0, 1.0};
        XmMatrixView sing2v;
        XmLinalg_MakeRowMajorView(sing2, 2, 2, &sing2v);
        c.Status(XmLinalg_ConditionEstimate(&sing2v, &opts, condWork, &condSent), XM_SINGULAR,
                 "条件数估计：奇异矩阵 ⇒ 奇异类失败码（结果结构预置哨兵）");
        c.Check(SameBits(condSent.rcond, lt::kSentinel) &&
                SameBits(condSent.condEstimate, lt::kSentinel) &&
                SameBits(condSent.err.abs, lt::kSentinel),
                "条件数估计：失败不写出参（结果结构保持哨兵值）");
        c.Check(condSent.cert == XM_CERT_EXACT,
                "条件数估计：失败不写出参（可判定性字段保持原值）");
    }

    return c.Report("LinalgContract");
}
