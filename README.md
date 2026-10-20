# XMath — 工业级数学库内核引擎

**精度一等公民**的 C++20 数学函数与数值算法内核。跨 Windows / Linux / macOS，**零强制外部依赖**。

> 本文档集（`txt/XMath/`）是 XMath 的**唯一设计事实源**；实现与公共头必须与本文档逐条对账，冲突以本文档为准并回改文档。

---

## 差异化：为什么又一个数学库

生态的功能覆盖早已饱和——符号代数有 SymEngine、稠密线性代数有 LAPACK/Eigen、特殊函数有 Boost.Math/GSL、ODE 有 SciML。真正的断裂在**横切契约**：

| 断裂 | XMath 的补法 |
|---|---|
| **精度断层** | 同一算法骨架模板化到 f32/f64/long double；公共 ABI 提供显式多档入口 |
| **可验证性断层** | 每个数值函数带 `XmErrBound`（误差**上界**）出参；判定类函数带 `XmCert`（可判定性四态） |
| **正确性断层** | oracle 交叉校验（MPFR/Arb 为 O1 级参照）+ ULP 级断言 + 收敛阶检验 |
| **确定性断层** | 全局 `-ffp-contract=off` + 超越函数自研 ⇒ 跨平台**位级可复现** |

详见 `txt/XMath/03_数值契约与精度策略.md` 与 `txt/XMath/27_生态对标与互操作策略.md`。

---

## 12 层全景

```
L11 数值平台与互操作 │ L10 计算几何 │ L9 自动微分 │ L8 随机数与统计
L7 特殊函数 │ L6 数值方法 │ L5 优化 │ L4 稀疏与图 │ L3 稠密线性代数
L2 符号代数(占位) │ L1 数论·多项式·有限域 │ L0-Arith 精确算术 │ L0-Core 契约底座
横切：可验证计算(V) · GPU 加速(G)
```

完整能力清单见 `txt/XMath/20_全景架构与功能覆盖总图.md`（**范围唯一事实源**）。

---

## 构建

```bash
# 日常开发（门禁主构型）⇒ 构建目录 build/dev
cmake --preset dev && cmake --build build/dev -j

# 测试
ctest --test-dir build/dev --output-on-failure

# 性能门禁（唯一有效构型）⇒ 构建目录 build/release
cmake --preset release && cmake --build build/release -j

# 零外部后端（语义门禁构型）⇒ 构建目录 build/nobackend
cmake --preset nobackend && cmake --build build/nobackend -j
```

> ⚠ **所有构建目录一律在仓库根的 `build/` 之下**（`build/dev`、`build/asan`、`build/release`…）。
> 仓库根**不得**出现 `build-*` 目录——由 `tools/plancheck.py` 的 L015 机械强制（`txt/XMath/01_工程与代码规范.md §1.1`）。

| 预设 | 用途 |
|---|---|
| `dev` | 日常开发、门禁主构型 |
| `asan` / `ubsan` / `tsan` | 消毒器 |
| `debug` | `-O0 -g` 断言全开 |
| `release` | `-O3` + LTO，**性能门禁唯一有效构型** |
| `fuzz` | libFuzzer + ASan（仅 Clang） |
| `nobackend` | 零外部后端（验证"后端缺失不改变语义"） |

⚠ 本机 Windows PATH 上没有 cmake / g++；完整 C++20 工具链在 **WSL**（GCC 15 / CMake 4.x / Ninja）。

---

## 目录

| 路径 | 内容 |
|---|---|
| `include/XMath/` | **公共头 = 冻结的 ABI 面**（接口先行） |
| `src/` | 实现，与 `include/` 同构；私有头放 `Internal/` |
| `cmake/layers/` | **每层一册** = 并行开发的互斥路权边界 |
| `tests/Framework/` | 自研测试框架（`xmt::`，零第三方依赖） |
| `tests/Unit/<层>/` | 按架构层分目录的测试 |
| `tools/` | 门禁脚本（`verify.py` 是 GATES 表**唯一真值源**） |
| `tools/gates/` | 各项门禁实现 |
| `txt/XMath/` | 设计资料 00–29（**唯一设计事实源**） |
| `txt/XMath/01_研究/` | 研究资料（外部证据，编号空间与设计集隔离） |
| `docs/ABI/` `docs/BENCH/` | ABI 快照 / 性能基线 |

---

## 文档索引

| # | 文档 | # | 文档 |
|---|---|---|---|
| 00 | 总纲与架构设计 | 15 | L11 数值平台与互操作设计 |
| 01 | 工程与代码规范 | 16 | 横切·可验证计算层设计 |
| 02 | 全景交付规划 | 17 | 横切·GPU 加速层设计 |
| 03 | **数值契约与精度策略** | 18 | 性能基准与验收 |
| 04 | L0 精确与任意精度算术设计 | 19 | 功能覆盖矩阵（进度唯一事实源） |
| 05 | L1 数论·多项式·有限域设计 | 20 | 全景架构与功能覆盖总图（范围唯一事实源） |
| 06 | L2 符号代数对接设计（占位） | 21 | 测试规范 |
| 07 | L3 稠密线性代数设计 | 22 | C++ 编码规范 |
| 08 | L4 稀疏与图设计 | 23 | 接口先行与公共头冻结计划 |
| 09 | L5 优化设计 | 24 | 内核边界评审与模块归属 |
| 10 | L6 数值方法设计 | 25 | 安全设计与健壮性 |
| 11 | L7 特殊函数设计 | 26 | 审计迭代台账 |
| 12 | L8 随机数与统计设计 | 27 | 生态对标与互操作策略 |
| 13 | L9 自动微分设计 | 28 | 路线风险与待裁项登记 |
| 14 | L10 计算几何设计 | 29 | 术语表与交叉引用索引 |

---

## 明确不做

符号代数内核、通用稠密 LA 全量、稀疏直接求解器、商业优化器、PDE 求解器、绘图/GUI。理由见 `txt/XMath/00_总纲与架构设计.md §1.3`。

---

## 许可

Copyright (c) 2026 XMath Project, Apache-2.0
