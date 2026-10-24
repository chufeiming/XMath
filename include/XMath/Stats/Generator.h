/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Generator.h
 *  模块:   stats（L8 随机数与统计） / generator（比特发生器族与流分离）
 *  职责:   PRNG 族（PCG64DXSM / PCG64 / xoshiro256++ / Philox-4x64 / SplitMix64）、
 *          流分离（advance / jump / long_jump）、播种（SeedSequence / OS 熵）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **默认档给 DXSM、PCG64 降为兼容档**（12 篇 §4.1 硬纪律 2）：PCG 的
 *      XSL-RR 输出在超大规模下可能产生低比特碰撞（可被 PractRand 检出），而
 *      DXSM 输出函数消除了该问题且性能相当 ⇒ 默认档必须是 DXSM。
 *
 *      **不提供 xoshiro256+**（12 篇 §4.1 硬纪律 1）：第三方实现文档明确
 *      「Xoshiro256+ … suffers linear dependency of the lower 4 bits」⇒
 *      本库**直接不提供**该枚举值（"不存在"优于"提供后禁用"：不提供就没有
 *      误用路径）。⇒ 公共头的 `XmStatsBitGenKind` 枚举里**不得出现** xoshiro256+
 *      的枚举项（测试套件按枚举项集合逐项核对，而非按文本匹配）。
 *
 *      **两层分离：BitGenerator 只出比特，Generator 才叠加分布**（12 篇 §4.2）：
 *      同种子下换分布类型不换比特序列 ⇒ 可做"只重跑分布层"的对照实验。
 *      复现契约要求同时记录 **kind + 种子 + 分布参数 + 版本**。
 *
 *      **浮点转换公式写死在头里**：`u = (bits >> 11) × 2⁻⁵³`（精确、无舍入、
 *      跨平台一致）⇒ 禁止用 `u × (high − low) + low` 的浮点乘法路径。
 *
 *      **流分离是概率性保证，不是绝对隔离**（12 篇 §4.3）：n 条子流的碰撞概率
 *      约 `n²·2⁻¹²⁸`；n = 2³² 时约 2⁻⁶⁴（可忽略但**不是零**）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision（仅标准整型与标准库 <stdint.h>/<stddef.h>）
 *  导出:   XmStatsBitGenKind、XmStatsBitGenerator、XmStatsSeedSequence、
 *          XmStatsGenerator、XmStats_BitGenCreate、XmStats_BitGenSeed、
 *          XmStats_BitGenNext64、XmStats_BitGenNext32、XmStats_BitGenAdvance、
 *          XmStats_BitGenJump、XmStats_BitGenLongJump、XmStats_SeedSequenceGenerate、
 *          XmStats_CsprngFill、XmStats_GeneratorCreate、XM_STATS_JUMP_STRIDE_PCG64
 *  不变量: ① 失败路径不写任何出参（22 篇 §3.1）；
 *          ② 同一 kind + 同一熵 ⇒ 同一位序列（12 篇 §4.9）；
 *          ③ 状态是值语义：结构体可按值拷贝，无隐藏分配、无全局可变状态；
 *          ④ BitGenNext32 的高 32 位先于低 32 位产出（与 64 位流的取法一致）
 *  线程:   confined（状态由调用方持有；同一实例不可并发写，副本可并发）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W8-L8a：L8 比特层公共头冻结 —— PRNG 族 + 流分离）
 *      2026-10-22  rev2  PCG 的 `jump` 步长由 2¹²⁷ 改为 2³²（理由见宏的注释）
 *      2026-10-22  rev3  **调查过"去掉 `bitgen` 的默认成员初始化 `{}`"，结论：净效果为负
 *                      ⇒ 已回退，保持 `bitgen{}` 原样**。调查与结论原样登记如下：
 *                      · **动机**：`{}` 会让 ABI 快照门禁（`tools/gates/abi.py`）**无法
 *                        解析该成员** ⇒ 门禁 G5 判"契约无法完整入快照，结论不可信"
 *                        （退出码 2 = SKIPPED）；且由此**误报** `XmStatsGenerator` 的
 *                        `sizeof = 8`（真实值 120，`offset(bitgen) = 8`）。
 *                      · **去掉后**：ABI 缺口消解、快照与编译器 `offsetof` 实测一致；
 *                        但 `tools/lint.py` 的 **L013** 随即判红（"版本化结构
 *                        `XmStatsBitGenerator` 局部裸声明未初始化"）⇒ **新增 1 条
 *                        lint ERROR**。
 *                      · **根因是两侧门禁各有一处缺陷**（均为工具侧，不在本层路权）：
 *                        ① `abi.py` 的 `RE_PLAIN_FIELD` **不剥成员初始化器** ⇒ 带
 *                          `{}` 的成员无法入快照；② `lint.py` L013 用"花括号深度 ≥ 1"
 *                          区分局部声明 ⇒ 把**结构体成员**误判为局部裸声明。
 *                      · **取舍**：lint 红条是**本层可避免的新增违例**（门禁 G3 直接
 *                        判红），而 ABI 缺口是**既有基线**（本次改动前即存在）⇒ 选
 *                        "lint 保持绿 + ABI 缺口作为工具缺陷上报"，不新增 lint 红条。
 *                      · **行为不变**：去掉 `{}` 也不改变任何在用行为（`XmStatsGenerator
 *                        g{};` 仍全零；`XmStats_GeneratorCreate` 本身整体覆写
 *                        `bitgen`）⇒ 本次回退**零行为变化**，只是保留 `{}` 写法。
 *      2026-10-23  rev4  **撤回 `XmStats_BitGenAdvance` 的 `XM_UNSUPPORTED` 承诺**
 *                        （公共面在说谎 ⇒ 28 篇 D-63）：原承诺写「该 kind 不支持按步推进
 *                        （**当前所有 kind 均支持**）」⇒ 那是**预留码被写成了承诺**
 *                        （措辞自己就承认该分支当前不可达）⇒ ⇒ 实现对非法 kind 的
 *                        `default:` 分支返回 `XM_BAD_PARAM`（与本头既有的
 *                        `@retval XM_BAD_PARAM`「kind 非法」一致）⇒ ⇒ **撤回该条
 *                        `@retval`**（**只改注释 ⇒ ABI 零漂移**），并在
 *                        `tests/Unit/Stats/TestStatsStream.cpp` 补一条在册断言
 *                        （非法 kind ⇒ `XM_BAD_PARAM`）把「`XM_UNSUPPORTED` 不可达」
 *                        钉成可执行的证伪器。⚠ **同头另有一处 `XM_UNSUPPORTED`
 *                        承诺（`XmStats_CsprngFill`：本平台无可用的 OS CSPRNG 入口）
 *                        不在本次撤回范围** —— 那是**真实可达**的路径，不得连坐。
 *      2026-10-24  rev5  **补登记 `XM_UNSUPPORTED`**（26 篇 A-144 的反向判据
 *                        `--bidir` 命中本文件 2 条 ⇒ 逐条判读确认**真缺口 2 条**）：
 *                        `XmStats_BitGenJump` / `XmStats_BitGenLongJump` 各补 1 条
 *                        `@retval XM_UNSUPPORTED`，写清触发条件（kind 为
 *                        `XM_BITGEN_SPLITMIX64` ⇒ 播种器不提供子流 / 长流跳跃）
 *                        ⇒ **纯注释变更 ⇒ 公共 API 签名与 ABI 零漂移**。
 *============================================================================*/
#ifndef XMATH_STATS_GENERATOR_H
#define XMATH_STATS_GENERATOR_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 比特发生器种类（枚举即 ABI；值一经发布即不可更改）[STABLE]
typedef enum XmStatsBitGenKind {
    XM_BITGEN_PCG64DXSM    = 0,  ///< **默认档**：PCG-XSL-RR-128/64 + DXSM 输出函数
    XM_BITGEN_PCG64        = 1,  ///< **兼容档**：PCG-XSL-RR-128/64（低比特碰撞风险）
    XM_BITGEN_XOSHIRO256PP = 2,  ///< xoshiro256++（**不含** xoshiro256+，见盒式头）
    XM_BITGEN_PHILOX4X64   = 3,  ///< Philox-4x64-10（计数器型；可直取任意 offset）
    XM_BITGEN_SPLITMIX64   = 4   ///< **仅作播种器**；不作为生产采样源
} XmStatsBitGenKind;

/// 比特发生器状态（值语义；**state/aux 视为不透明**，调用方不得直接读写）
/// @note 布局随 kind 而定 ⇒ 跨语言绑定时必须只经 `XmStats*` 接口访问
typedef struct XmStatsBitGenerator {
    uint32_t structSize;  ///< 调用方必须填 `sizeof(XmStatsBitGenerator)`
    uint8_t  kind;        ///< XmStatsBitGenKind；由 `XmStats_BitGenCreate` 写入
    uint8_t  reserved[7]; ///< 保留；**必须置 0**
    uint64_t state[8];    ///< 内部状态（布局随 kind 而定；**视为不透明**）
    uint64_t aux[4];      ///< 附加状态（PCG 的 inc / Philox 的 key 等）
} XmStatsBitGenerator;

/// 播种序列（熵的来源被显式分离）
/// @note `entropy` 为 NULL 时**必须**先用 `XmStats_CsprngFill` 取根种子
typedef struct XmStatsSeedSequence {
    uint32_t           structSize;  ///< 调用方必须填 `sizeof(XmStatsSeedSequence)`
    uint32_t           nChildren;   ///< 子流个数；>= 1
    const uint64_t*    entropy;     ///< 初始熵；可为 NULL（此时须先取 OS 熵）
    uint32_t           entropyLen;  ///< entropy 的元素个数
    const uint64_t*    spawnKey;    ///< 派生键（子流索引的混合输入）；可为 NULL
    uint32_t           spawnKeyLen; ///< spawnKey 的元素个数
    uint8_t            reserved[16];///< 保留；**必须置 0**
} XmStatsSeedSequence;

/// 分布层发生器（内嵌比特发生器；值语义 ⇒ 复制即复制状态）
typedef struct XmStatsGenerator {
    uint32_t            structSize; ///< 调用方必须填 `sizeof(XmStatsGenerator)`
    uint8_t             reserved[3];///< 保留；**必须置 0**
    XmStatsBitGenerator bitgen{};    ///< 内嵌的比特发生器（值语义；零初始化）
} XmStatsGenerator;

/// PCG 的 `jump` 步长（2³² 步）[STABLE]
/// @note `advance(n · XM_STATS_JUMP_STRIDE_PCG64)` 与 `jump(n)` 等价（12 篇 §6 锚点 5）
/// @note **为什么是 2³² 而不是原 PCG 的 2¹²⁷**：本 LCG 的周期是 2¹²⁸，而"推进
///       S 步"这个映射的轨道长度 = 2¹²⁸ / gcd(S, 2¹²⁸)；取 S = 2¹²⁷ 时轨道长度
///       只有 2 ⇒ 子流 n 与子流 n−2 **必然重合**（确定性碰撞）。取 S = 2³² 时
///       轨道长度 = 2⁹⁶ ⇒ n < 2³² 的子流两两不重合，且 n·2³² 仍可用 uint64
///       表达 ⇒ 公共面可逐位对账（12 篇 §4.3 的登记条目）。
#define XM_STATS_JUMP_STRIDE_PCG64 UINT64_C(0x100000000)

/**
 * @brief 创建并播种一个比特发生器。 [STABLE]
 * @param[out] bg         比特发生器；失败时不写。
 * @param[in]  kind       生成器种类（XmStatsBitGenKind）。
 * @param[in]  entropy    初始熵（uint64 数组）；可为 NULL（此时按零熵播种）。
 * @param[in]  entropyLen entropy 的元素个数。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          创建成功。
 * @retval XM_BAD_PARAM   bg 为空指针、kind 非法、或 structSize 不匹配。
 * @note 熵经 SplitMix64 混合后注入各引擎 ⇒ 相邻种子产生差异极大的流。
 * @warning **PRNG 不是 CSPRNG**：不得用于密钥、令牌、会话 ID、一次性口令
 *          （12 篇 §4.6；PRNG 的输出可由少量比特反推）。
 * @see XmStats_BitGenSeed(), XmStats_CsprngFill()
 */
XmStatus XmStats_BitGenCreate(XmStatsBitGenerator* bg, XmStatsBitGenKind kind,
                               const uint64_t* entropy, uint32_t entropyLen);

/**
 * @brief 用新的熵重新播种一个已存在的比特发生器（保持其 kind）。 [STABLE]
 * @param[out] bg         比特发生器；失败时不写。
 * @param[in]  entropy    初始熵（uint64 数组）；可为 NULL（此时按零熵播种）。
 * @param[in]  entropyLen entropy 的元素个数。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          播种成功。
 * @retval XM_BAD_PARAM   bg 为空指针、kind 非法、或 structSize 不匹配。
 * @note 同一熵 ⇒ 同一状态 ⇒ 同一后续序列（12 篇 §4.9 的确定性承诺）。
 * @see XmStats_BitGenCreate()
 */
XmStatus XmStats_BitGenSeed(XmStatsBitGenerator* bg, const uint64_t* entropy,
                             uint32_t entropyLen);

/**
 * @brief 取下一个 64 位随机字。 [STABLE]
 * @param[in,out] bg  比特发生器（状态被推进）。
 * @param[out]    out 输出字；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          取值成功。
 * @retval XM_BAD_PARAM   bg/out 为空指针，或 structSize 不匹配。
 * @note 整数路径 ⇒ 跨平台位级一致（03 篇 §6.2 的 FMA / 扩展精度问题不影响本层）。
 * @see XmStats_BitGenNext32()
 */
XmStatus XmStats_BitGenNext64(XmStatsBitGenerator* bg, uint64_t* out);

/**
 * @brief 取下一个 32 位随机字。 [STABLE]
 * @param[in,out] bg  比特发生器（状态被推进）。
 * @param[out]    out 输出字；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          取值成功。
 * @retval XM_BAD_PARAM   bg/out 为空指针，或 structSize 不匹配。
 * @note 由 64 位字折叠而来（高 32 位先出）；与 64 位流的取法保持一致。
 * @see XmStats_BitGenNext64()
 */
XmStatus XmStats_BitGenNext32(XmStatsBitGenerator* bg, uint32_t* out);

/**
 * @brief 把状态向前推进 delta 步（"往前走 delta 步"）。 [STABLE]
 * @param[in,out] bg    比特发生器（状态被推进）。
 * @param[in]     delta 推进步数。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          推进成功。
 * @retval XM_BAD_PARAM   bg 为空指针、kind 非法、或 structSize 不匹配。
 * @note **与 `jump` 语义不同、不可混用**：`advance` 按**样本数**切分并行工作，
 *       `jump` 按**任务**切分出互不重叠的子流（12 篇 §4.3）。
 * @note 推进是**确定性的**：同一状态 + 同一 delta ⇒ 同一后续序列（可复现）。
 * @see XmStats_BitGenJump(), XmStats_BitGenLongJump()
 */
XmStatus XmStats_BitGenAdvance(XmStatsBitGenerator* bg, uint64_t delta);

/**
 * @brief 跳到第 n 条子流（与 `advance` 语义不同）。 [STABLE]
 * @param[in,out] bg 比特发生器（状态被推进到第 n 条子流的起点）。
 * @param[in]     n  子流序号（0 表示不跳）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          跳跃成功。
 * @retval XM_BAD_PARAM   bg 为空指针、kind 非法、或 structSize 不匹配。
 * @retval XM_UNSUPPORTED 发生器 kind 为 `XM_BITGEN_SPLITMIX64`（SplitMix64 是
 *                         **播种器**，不提供子流跳跃；失败时不写出参）。
 * @note **步长随 kind 而定**：PCG64/DXSM 为 2³² 步（`XM_STATS_JUMP_STRIDE_PCG64`）；
 *       xoshiro256++ 为 2¹²⁸ 步；Philox-4x64 为直接改计数器（任意 offset）。
 * @note **碰撞概率**：n 条子流互相碰撞的概率约 `n²·2⁻¹²⁸`（n = 2³² 时约 2⁻⁶⁴）
 *       ⇒ **概率性保证，非绝对隔离**。
 * @note **但本实现的步长 2³² 使 n < 2⁹⁶ 的子流确定性互不重合**（轨道长度 2⁹⁶）
 *       ⇒ 上面那句概率性表述只在子流数逼近周期尺度时才起作用。
 * @note 跳跃是**纯状态变换**：不消耗任何随机数 ⇒ 跳跃前后的序列关系可复算。
 * @see XmStats_BitGenLongJump(), XmStats_BitGenAdvance()
 */
XmStatus XmStats_BitGenJump(XmStatsBitGenerator* bg, uint64_t n);

/**
 * @brief 跳到第 n 条"长流"（步长比 `jump` 大得多，用于二级切分）。 [STABLE]
 * @param[in,out] bg 比特发生器（状态被推进到第 n 条长流的起点）。
 * @param[in]     n  长流序号（0 表示不跳）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          跳跃成功。
 * @retval XM_BAD_PARAM   bg 为空指针、kind 非法、或 structSize 不匹配。
 * @retval XM_UNSUPPORTED 发生器 kind 为 `XM_BITGEN_SPLITMIX64`（SplitMix64 是
 *                         **播种器**，不提供长流跳跃；失败时不写出参）。
 * @note xoshiro256++ 的长跳步长为 2¹⁹² 步（普通跳为 2¹²⁸ 步）；PCG64/DXSM 的
 *       长跳步长为 2⁶⁴ 步 ⇒ `long_jump(n)` ≡ `jump(n·2³²)`（同源、长步长）。
 * @note 碰撞概率同 `jump`：`n²·2⁻¹²⁸`，**非绝对隔离**。
 * @see XmStats_BitGenJump()
 */
XmStatus XmStats_BitGenLongJump(XmStatsBitGenerator* bg, uint64_t n);

/**
 * @brief 由熵与 spawnKey 派生子流种子序列。 [STABLE]
 * @param[in]  seq  播种序列描述。
 * @param[out] out  派生的种子（uint64 数组，至少 seq->nChildren 个元素）。
 * @param[in]  count 需要的种子个数（须 >= seq->nChildren）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          派生成功。
 * @retval XM_BAD_PARAM   seq/out 为空指针、nChildren < 1、count 不足、
 *                        或 structSize 不匹配。
 * @note **spawnKey 是"相邻种子产生差异极大的流"的关键**（12 篇 §2.2）⇒
 *       并行子流**必须**经 spawnKey 派生，**禁止** `root_seed + worker_id`
 *       （研究陷阱⑤：可枚举 / 流相关）。
 * @see XmStatsSeedSequence
 */
XmStatus XmStats_SeedSequenceGenerate(const XmStatsSeedSequence* seq, uint64_t* out,
                                      uint32_t count);

/**
 * @brief 从操作系统 CSPRNG 取不可预测字节（**唯一的根熵来源**）。 [STABLE]
 * @param[out] buf    目标缓冲。
 * @param[in]  nBytes 字节数。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          取熵成功。
 * @retval XM_BAD_PARAM   buf 为空指针且 nBytes > 0。
 * @retval XM_UNSUPPORTED 本平台无可用的 OS CSPRNG 入口。
 * @note **不可复现、不可复现、不可复现**（12 篇 §4.6 连写三次以示强调）：
 *       两次调用给出不同的内容 ⇒ **不可用于任何需要可复现的场景**。
 * @note 输出**必须由调用方自行记录**才能复现（写日志 / 存盘）。
 * @warning 本函数**不播种** PRNG；它是"取根种子"的一步，播种由
 *          `XmStats_BitGenSeed` 完成。
 * @see XmStats_BitGenSeed()
 */
XmStatus XmStats_CsprngFill(void* buf, size_t nBytes);

/**
 * @brief 创建并播种一个分布层发生器。 [STABLE]
 * @param[out] g          发生器；失败时不写。
 * @param[in]  kind       比特发生器种类。
 * @param[in]  entropy    初始熵（uint64 数组）；可为 NULL。
 * @param[in]  entropyLen entropy 的元素个数。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK          创建成功。
 * @retval XM_BAD_PARAM   g 为空指针、kind 非法、或 structSize 不匹配。
 * @note 发生器是**值语义**：按值拷贝即复制了比特层状态 ⇒ 天然支持"分支探索"
 *       （每个线程一份副本，各走各的流）。
 * @see XmStats_BitGenCreate()
 */
XmStatus XmStats_GeneratorCreate(XmStatsGenerator* g, XmStatsBitGenKind kind,
                                  const uint64_t* entropy, uint32_t entropyLen);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_STATS_GENERATOR_H */
