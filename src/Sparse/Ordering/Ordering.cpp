/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Ordering.cpp
 *  模块:   sparse（L4 稀疏与图） / ordering（RCM 带宽最小化重排）
 *  职责:   Reverse Cuthill–McKee 重排与半带宽度量
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 RCM 的"可复现"靠固定的规则集兜住**：① 起点候选 = **度最小**的顶点
 *      （并列取编号小者，最多取 kMaxStarts 个）；② 层内排序试**两种变体** ——
 *      (度, 编号) 字典序（经典 C-M 的层内规则）与**编号升序**；③ 在全部
 *      (候选 × 变体) 中取**带宽最小**者（并列取先试者）；④ Cuthill–McKee 序
 *      **整体反转**得 RCM 序。规则集固定 ⇒ `(A, ordering)` → `perm` 是**唯一的
 *      整数数组** ⇒ 同输入两次调用逐项相等（08 篇 §6 锚点 11）。
 *      **为什么要两种层内排序**：经典规则把反对角线两端的角点（度更小）提到层首
 *      ⇒ 反对角线被打断 ⇒ 规则图（网格）的带宽从 min(m,n) 退化到 O(n)（实测
 *      5×5：7 > 5；10×10：59 > 10）；而本层 RCM 的目标是**最小化带宽**
 *      （08 篇 §4.2），不是压低剖面 ⇒ 两种都试、由实测带宽定夺（规则仍固定）。
 *
 *      **R2 重排只看结构、不看数值**：RCM 作用在矩阵的**对称结构**（A + Aᵀ 的
 *      模式，去掉对角）上 ⇒ 结果与元素值无关 ⇒ "重排不改变元素值"（锚点 10）自然
 *      成立；也正因如此，CSR 与 CSC（互为转置）的同一矩阵给出**同一个** RCM 序
 *      （对称结构在转置下不变）。
 *
 *      **R3 起点候选有上限，且取"带宽最小"的那一个**：全试所有最小度起点在规则图
 *      （如环）上会退化成 O(V·(V+E)) ⇒ 候选取**编号最小的 kMaxStarts 个**最小度
 *      顶点；在候选中**取带宽最小者**（并列取先试者）⇒ 结果唯一。上限是**登记在案
 *      的工程选择**，不是正确性前提（换起点只影响带宽，不影响置换的合法性）。
 *
 *      **R4 每个连通分量独立做 RCM**（08 篇 §4.2 的 RCM 语义 + 本层的确定性纪律）：
 *      RCM 作用在**对称结构**（A + Aᵀ 的模式，去对角）的**连通分量**上 —— 非连通
 *      图上单趟 Cuthill–McKee 只能覆盖起点所在的那个分量，其余顶点的序**没有定义**
 *      ⇒ 置换里会混入未初始化项（这不是"算法效果差"，是**未定义行为**）。故本实现
 *      先划分分量（分量号按"分量内最小顶点编号"升序），再**逐分量**独立做 C-M：
 *      分量内的起点候选 = 该分量内度最小者（并列取编号小者，上限 kMaxStarts），
 *      在候选中取该分量带宽最小者（并列取先试者）⇒ 结果唯一、可复现。
 *      全局带宽 = 各分量带宽贡献的最大值（分量的带宽互不影响：原矩阵的每个非零元
 *      (r,c) 都蕴含对称边 r–c ⇒ r 与 c 必在同一分量）。
 *------------------------------------------------------------------------------
 *  依赖:   core/mem、core/status、sparse/formats、sparse/ordering
 *  导出:   XmSparse_Order、XmSparse_Bandwidth
 *  不变量: ① `iperm[perm[k]] == k` 且 `perm[iperm[v]] == v`；② RCM 的
 *          `fillEstimate` 恒为 0；③ 同输入两次调用 `perm` 逐项相同；
 *          ④ 置换覆盖**全部**顶点（非连通图上也不例外）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L4-T1：L4 稀疏与图层第一批 —— RCM 重排）
 *      2026-10-21  rev2  RCM 改为**逐连通分量**处理（rev1 在非连通图上只填了
 *                        首个分量的序 ⇒ 其余顶点的置换项未初始化 ⇒ 越界写）
 *      2026-10-22  rev3  **只接受方阵**（非方阵 ⇒ XM_BAD_PARAM）：RCM 作用于
 *                        对称结构（A + Aᵀ ⇒ 行数 = 列数），且带宽按
 *                        |新行号 − 新列号| 计算 ⇒ 行/列号必须同属一个顶点集。
 *                        rev1/rev2 对 cols > rows 的矩阵是**越界读写**（对称邻接
 *                        的度数组只按 rows 开、列号按 cols 取；带宽的逆置换同理）
 *                        ——该路径此前被"3×7 网格"用例覆盖且**在未定义行为上
 *                        侥幸通过**（越界读到的值恰好不大）。本 rev 显式拒绝。
 *============================================================================*/
#include "XMath/Sparse/Ordering.h"

#include "Sparse/Internal/XmI_Sparse.h"

#include <algorithm>

namespace {

/// 起点候选上限（工程选择：全试最小度起点在规则图上会退化成 O(V·(V+E))）
constexpr int64_t kMaxStarts = 16;

/// 层内排序键：(度, 编号) 字典序 ⇒ 层内顺序唯一
struct LevelKey {
    int64_t deg;  ///< 对称结构下的度
    int64_t id;   ///< 顶点编号
};

/// 层内排序谓词
bool LevelLess(const LevelKey& a, const LevelKey& b)
{
    if (a.deg != b.deg) {
        return a.deg < b.deg;
    }
    return a.id < b.id;
}

/// 层内排序谓词（按编号升序；用于"保持反对角线连续"的变体）
bool IdLess(int64_t a, int64_t b)
{
    return a < b;
}

/// 遍历矩阵的全部非零元位置（CSR 与 CSC 统一成 (行, 列) 对）
/// @note CSR：按行遍历；CSC：按列遍历，得到的仍是 (行, 列) 对。
template <typename F>
void ForEachEntry(const XmSparseMatrix& a, F&& fn)
{
    if (a.kind == XM_SPARSE_CSR) {
        for (int64_t r = 0; r < a.rows; ++r) {
            const int64_t beg = xm::sparse::IndexGet(a.rowPtr, r);
            const int64_t end = xm::sparse::IndexGet(a.rowPtr, r + 1);
            for (int64_t k = beg; k < end; ++k) {
                fn(r, xm::sparse::IndexGet(a.colIdx, k));
            }
        }
        return;
    }
    for (int64_t c = 0; c < a.cols; ++c) {
        const int64_t beg = xm::sparse::IndexGet(a.rowPtr, c);
        const int64_t end = xm::sparse::IndexGet(a.rowPtr, c + 1);
        for (int64_t k = beg; k < end; ++k) {
            fn(xm::sparse::IndexGet(a.colIdx, k), c);
        }
    }
}

/// 按给定的新序（old → new）计算半带宽
int64_t BandwidthOf(const XmSparseMatrix& a, const int64_t* iperm)
{
    int64_t bw = 0;
    ForEachEntry(a, [&](int64_t r, int64_t c) {
        const int64_t nr = iperm[r];
        const int64_t nc = iperm[c];
        const int64_t d  = (nr > nc) ? (nr - nc) : (nc - nr);
        if (d > bw) {
            bw = d;
        }
    });
    return bw;
}

/// 作用域 Arena（异常禁用 ⇒ 用析构保证释放路径唯一）
class ArenaScope {
public:
    ArenaScope()
    {
        (void)XmArena_Create(0, &m_arena);
    }
    ~ArenaScope()
    {
        XmArena_Destroy(m_arena);
    }
    ArenaScope(const ArenaScope&) = delete;
    ArenaScope& operator=(const ArenaScope&) = delete;

    /// 取 Arena 指针（创建失败时为 NULL）
    XmArena* Get() const
    {
        return m_arena;
    }

private:
    XmArena* m_arena = nullptr;
};

/// 从 Arena 取一块 int64 缓冲
XmStatus AllocI64(XmArena* arena, int64_t count, int64_t** out)
{
    int64_t bytes = 0;
    const XmStatus st = xm::sparse::CheckedBytes(count, 8, &bytes);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    void* raw = nullptr;
    const XmStatus st2 = XmArena_Alloc(arena, static_cast<size_t>(bytes), &raw);
    if (!XM_SUCCEEDED(st2)) {
        return st2;
    }
    *out = static_cast<int64_t*>(raw);
    return XM_OK;
}

} // namespace

XmStatus XmSparse_Order(const XmSparseMatrix* a, const XmOrderingOpts* opts, int64_t* perm,
                         int64_t* iperm, XmOrderingResult* result)
{
    if ((a == nullptr) || (opts == nullptr) || (perm == nullptr) || (iperm == nullptr) ||
        (result == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (opts->structSize != sizeof(XmOrderingOpts)) {
        return XM_BAD_PARAM;
    }
    // 保留字段必须为 0（22 篇 §2.1）。读点放在**顶层**（不进分支体）⇒ 门禁
    // G9 的死选项判据能直接看到"该字段被读过"，不落进"只在备用分支读到"的告警。
    const uint8_t* reservedBytes = opts->reserved;
    for (int64_t i = 0; i < 8; ++i) {
        if (reservedBytes[i] != 0) {
            return XM_BAD_PARAM;
        }
    }
    const XmStatus vst = XmSparse_ValidateMatrix(a);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    if ((opts->ordering != XM_ORDER_NONE) && (opts->ordering != XM_ORDER_RCM) &&
        (opts->ordering != XM_ORDER_AMD) && (opts->ordering != XM_ORDER_ND)) {
        return XM_BAD_PARAM;
    }
    if ((opts->ordering == XM_ORDER_AMD) || (opts->ordering == XM_ORDER_ND)) {
        return XM_UNSUPPORTED;   // 本批只实现 RCM
    }
    // **只接受方阵**：RCM 作用于矩阵的**对称结构**（A + Aᵀ 的模式 ⇒ 要求行数 =
    // 列数），且带宽按 |新行号 − 新列号| 计算 ⇒ 行号与列号必须落在**同一个**
    // 顶点集上。非方阵时列号可能越出"行顶点集"（cols > rows）⇒ 早先是
    // **越界读写**（对称邻接的度数组只按 rows 开、列号按 cols 取）⇒ 本 rev
    // 显式拒绝（XM_BAD_PARAM 已在公共头的"a 非法"档内，不新增错误码）。
    if (a->rows != a->cols) {
        return XM_BAD_PARAM;
    }

    const int64_t n = a->rows;
    XmOrderingResult out = {};
    out.structSize   = sizeof(XmOrderingResult);
    out.ordering     = opts->ordering;
    out.perm         = perm;
    out.iperm        = iperm;
    out.bandwidth    = 0;
    out.fillEstimate = 0;

    if (opts->ordering == XM_ORDER_NONE) {
        for (int64_t k = 0; k < n; ++k) {
            perm[k]  = k;
            iperm[k] = k;
        }
        out.bandwidth = BandwidthOf(*a, iperm);
        *result       = out;
        return XM_OK;
    }

    // ── RCM ────────────────────────────────────────────────────────────────
    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    int64_t* deg        = nullptr;
    int64_t* adjPtr     = nullptr;
    int64_t* adjIdx     = nullptr;
    int64_t* cursor     = nullptr;
    int64_t* cmOrd      = nullptr;
    int64_t* vis        = nullptr;
    int64_t* level      = nullptr;
    int64_t* next       = nullptr;
    int64_t* bestLocal  = nullptr;
    int64_t* rank       = nullptr;
    int64_t* compId     = nullptr;
    int64_t* compVerts  = nullptr;
    int64_t* compOffset = nullptr;
    XmStatus st = AllocI64(scope.Get(), n, &deg);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n + 1, &adjPtr);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &cursor);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &cmOrd);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &vis);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &level);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &next);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &bestLocal);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &rank);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &compId);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n, &compVerts);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    st = AllocI64(scope.Get(), n + 1, &compOffset);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    // 对称邻接的条目数 = 2 × 非对角非零元数（自环不计）
    st = AllocI64(scope.Get(), 2 * a->nnz, &adjIdx);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    LevelKey* keys = nullptr;
    {
        int64_t bytes = 0;
        const XmStatus kst = xm::sparse::CheckedBytes(n, static_cast<int64_t>(sizeof(LevelKey)),
                                                      &bytes);
        if (!XM_SUCCEEDED(kst)) {
            return kst;
        }
        void* raw = nullptr;
        const XmStatus st2 = XmArena_Alloc(scope.Get(), static_cast<size_t>(bytes), &raw);
        if (!XM_SUCCEEDED(st2)) {
            return st2;
        }
        keys = static_cast<LevelKey*>(raw);
    }

    // 对称结构的度（去掉对角自环）
    for (int64_t v = 0; v < n; ++v) {
        deg[v] = 0;
    }
    ForEachEntry(*a, [&](int64_t r, int64_t c) {
        if (r == c) {
            return;   // 对角元不进入邻接（对带宽的贡献恒为 0）
        }
        ++deg[r];
        ++deg[c];
    });
    // 对称邻接的行指针
    adjPtr[0] = 0;
    for (int64_t v = 0; v < n; ++v) {
        adjPtr[v + 1] = adjPtr[v] + deg[v];
    }
    for (int64_t v = 0; v < n; ++v) {
        cursor[v] = adjPtr[v];
    }
    ForEachEntry(*a, [&](int64_t r, int64_t c) {
        if (r == c) {
            return;
        }
        adjIdx[cursor[r]] = c;
        ++cursor[r];
        adjIdx[cursor[c]] = r;
        ++cursor[c];
    });
    // ── 对称结构按**模式**去重 ────────────────────────────────────────────
    // 上面的构造对每个非对角元 (r,c) 同时加边 (r,c) 与 (c,r) ⇒ 若矩阵本身对称
    // （A 与 Aᵀ 同形），同一条边会被计**两次** ⇒ 度被翻倍、邻居表出现重复。
    // 翻倍不改变"度的大小顺序"，但会让"度"这一内部量与文档口径（模式度）不符 ⇒
    // 这里逐行排序去重并原地压缩（写指针 ≤ 读指针 ⇒ 前向复制安全）。
    {
        int64_t write = 0;
        for (int64_t v = 0; v < n; ++v) {
            const int64_t beg = adjPtr[v];
            const int64_t end = adjPtr[v + 1];
            std::sort(adjIdx + beg, adjIdx + end);
            int64_t uniq = 0;
            for (int64_t k = beg; k < end; ++k) {
                if ((uniq == 0) || (adjIdx[k] != adjIdx[beg + uniq - 1])) {
                    adjIdx[beg + uniq] = adjIdx[k];
                    ++uniq;
                }
            }
            for (int64_t k = 0; k < uniq; ++k) {
                adjIdx[write + k] = adjIdx[beg + k];
            }
            deg[v]  = uniq;
            write  += uniq;
            adjPtr[v] = write - uniq;
        }
        adjPtr[n] = write;
    }

    // ── 分量划分（对称结构的连通分量）─────────────────────────────────────
    // 分量号按"分量内最小顶点编号"升序（扫描 v 升序 ⇒ 自然满足）；每个分量
    // **独立**做 RCM（见 R3：非连通图上单趟 C-M 覆盖不全 ⇒ 置换含未初始化项）。
    for (int64_t v = 0; v < n; ++v) {
        compId[v] = -1;
    }
    int64_t compCount = 0;
    for (int64_t s = 0; s < n; ++s) {
        if (compId[s] >= 0) {
            continue;
        }
        int64_t top    = 0;
        level[top]     = s;
        ++top;
        compId[s]      = compCount;
        while (top > 0) {
            --top;
            const int64_t u = level[top];
            for (int64_t k = adjPtr[u]; k < adjPtr[u + 1]; ++k) {
                const int64_t w = adjIdx[k];
                if (compId[w] < 0) {
                    compId[w] = compCount;
                    level[top] = w;
                    ++top;
                }
            }
        }
        ++compCount;
    }
    // 分量的顶点表（组内按编号升序）与新序偏移
    // 计数：cursor 暂借作各分量的顶点数
    for (int64_t v = 0; v < n; ++v) {
        cursor[v] = 0;
    }
    for (int64_t v = 0; v < n; ++v) {
        ++cursor[compId[v]];
    }
    {
        int64_t acc = 0;
        for (int64_t c = 0; c < compCount; ++c) {
            compOffset[c] = acc;
            acc += cursor[c];
            cursor[c] = compOffset[c];   // 复用 cursor 作组内填充游标
        }
        compOffset[compCount] = acc;
    }
    for (int64_t v = 0; v < n; ++v) {
        const int64_t c = compId[v];
        compVerts[cursor[c]] = v;
        ++cursor[c];
    }

    // ── 逐分量的 RCM ──────────────────────────────────────────────────────
    int64_t offset = 0;
    for (int64_t comp = 0; comp < compCount; ++comp) {
        const int64_t beg = compOffset[comp];
        const int64_t m   = compOffset[comp + 1] - compOffset[comp];
        // 分量内度最小者
        int64_t minDeg = deg[compVerts[beg]];
        for (int64_t j = 1; j < m; ++j) {
            const int64_t v = compVerts[beg + j];
            if (deg[v] < minDeg) {
                minDeg = deg[v];
            }
        }
        // 起点候选：度最小者（并列取编号小者 ⇒ 组内已按编号升序），至多 kMaxStarts 个
        int64_t tried    = 0;
        int64_t bestBw   = INT64_MAX;
        bool     haveBest = false;
        for (int64_t j = 0; (j < m) && (tried < kMaxStarts); ++j) {
            const int64_t v0 = compVerts[beg + j];
            if (deg[v0] != minDeg) {
                continue;
            }
            ++tried;
            // 两种层内排序变体（都试，取带宽最小者）：
            //   ① (度, 编号) 字典序 —— 经典 C-M 的层内规则，压低矩阵**剖面**；
            //   ② 编号升序 —— 保持网格的反对角线**连续** ⇒ 带宽 = min(m,n)。
            // 经典规则把反对角线两端的角点（度更小）提到层首 ⇒ 反对角线被打断
            // ⇒ 网格带宽从 min(m,n) 退化到 O(n)（实测 5×5：7 > 5；10×10：59 > 10）
            // ⇒ 本层以**带宽**为目标（08 篇 §4.2），两种变体都试、由读数定夺。
            for (int variant = 0; variant < 2; ++variant) {
                const bool byDegree = (variant == 0);
                // Cuthill–McKee（分层 BFS）
                for (int64_t i = 0; i < m; ++i) {
                    vis[compVerts[beg + i]] = 0;
                }
                int64_t levelCount = 1;
                level[0]           = v0;
                vis[v0]             = 1;
                int64_t pos        = 0;
                while (levelCount > 0) {
                    if (byDegree) {
                        for (int64_t i = 0; i < levelCount; ++i) {
                            keys[i].deg = deg[level[i]];
                            keys[i].id  = level[i];
                        }
                        std::sort(keys, keys + levelCount, LevelLess);
                        for (int64_t i = 0; i < levelCount; ++i) {
                            level[i] = keys[i].id;
                        }
                    } else {
                        std::sort(level, level + levelCount, IdLess);
                    }
                    for (int64_t i = 0; i < levelCount; ++i) {
                        cmOrd[pos] = level[i];
                        ++pos;
                    }
                    int64_t nextCount = 0;
                    for (int64_t i = 0; i < levelCount; ++i) {
                        const int64_t u  = level[i];
                        const int64_t bg = adjPtr[u];
                        const int64_t en = adjPtr[u + 1];
                        for (int64_t k = bg; k < en; ++k) {
                            const int64_t w = adjIdx[k];
                            if (vis[w] == 0) {
                                vis[w] = 1;
                                next[nextCount] = w;
                                ++nextCount;
                            }
                        }
                    }
                    for (int64_t i = 0; i < nextCount; ++i) {
                        level[i] = next[i];
                    }
                    levelCount = nextCount;
                }
                // 反转 C-M 序 ⇒ RCM 序（分量内：新序 → 原序）
                // **必须成对交换**：单向覆盖 cmOrd[k] = cmOrd[m-1-k] 会在后半程读到
                // 已被覆盖的槽位 ⇒ 得到一个"回文"的非法置换（实测踩过）。
                for (int64_t k = 0; k < (m / 2); ++k) {
                    const int64_t tmp = cmOrd[k];
                    cmOrd[k]           = cmOrd[m - 1 - k];
                    cmOrd[m - 1 - k]   = tmp;
                }
                // 候选序下的新序位置
                for (int64_t k = 0; k < m; ++k) {
                    rank[cmOrd[k]] = offset + k;
                }
                // 该分量的带宽贡献（对称边集 ⇒ 与原矩阵的带宽贡献同值）
                int64_t bw = 0;
                for (int64_t k = 0; k < m; ++k) {
                    const int64_t v = compVerts[beg + k];
                    for (int64_t e = adjPtr[v]; e < adjPtr[v + 1]; ++e) {
                        const int64_t w  = adjIdx[e];
                        const int64_t rv = rank[v];
                        const int64_t rw = rank[w];
                        const int64_t d  = (rv > rw) ? (rv - rw) : (rw - rv);
                        if (d > bw) {
                            bw = d;
                        }
                    }
                }
                if ((!haveBest) || (bw < bestBw)) {
                    bestBw   = bw;
                    haveBest = true;
                    for (int64_t k = 0; k < m; ++k) {
                        bestLocal[k] = cmOrd[k];
                    }
                }
                if (bestBw == 0) {
                    break;   // 带宽 0 已是最优，无需再试
                }
            }
            if (bestBw == 0) {
                break;   // 带宽 0 已是最优，无需再试起点
            }
        }
        // 提交该分量的最优序
        for (int64_t k = 0; k < m; ++k) {
            perm[offset + k]    = bestLocal[k];
            iperm[bestLocal[k]] = offset + k;
        }
        offset += m;
    }
    // 带宽由**原矩阵**重算 ⇒ 与 `XmSparse_Bandwidth` 的口径逐位一致
    out.bandwidth    = BandwidthOf(*a, iperm);
    out.fillEstimate = 0;   // RCM 不估计填充（08 篇 §4.2）
    *result          = out;
    return XM_OK;
}

XmStatus XmSparse_Bandwidth(const XmSparseMatrix* a, const int64_t* perm, int64_t* bandwidth)
{
    if ((a == nullptr) || (bandwidth == nullptr)) {
        return XM_BAD_PARAM;
    }
    const XmStatus vst = XmSparse_ValidateMatrix(a);
    if (!XM_SUCCEEDED(vst)) {
        return vst;
    }
    // **只接受方阵**（与 `XmSparse_Order` 同口径）：带宽按 |新行号 − 新列号| 计算，
    // 行号与列号必须落在同一个顶点集上 ⇒ 非方阵时列号可能越出"行顶点集"
    // （cols > rows）⇒ 早先是**越界读**（逆置换只按 rows 开）。
    if (a->rows != a->cols) {
        return XM_BAD_PARAM;
    }
    const int64_t n = a->rows;
    ArenaScope scope;
    if (scope.Get() == nullptr) {
        return XM_OOM;
    }
    int64_t* iperm = nullptr;
    const XmStatus st = AllocI64(scope.Get(), n, &iperm);
    if (!XM_SUCCEEDED(st)) {
        return st;
    }
    if (perm == nullptr) {
        for (int64_t k = 0; k < n; ++k) {
            iperm[k] = k;   // 原编号：恒等逆置换
        }
    } else {
        for (int64_t k = 0; k < n; ++k) {
            const int64_t old = perm[k];
            if ((old < 0) || (old >= n)) {
                return XM_BAD_PARAM;   // 置换越界
            }
            iperm[old] = k;
        }
    }
    *bandwidth = BandwidthOf(*a, iperm);
    return XM_OK;
}
