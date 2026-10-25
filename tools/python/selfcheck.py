#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/python/selfcheck.py
模块:   l11-platform（Python ctypes 绑定层） / selfcheck（零依赖自检）
职责:   绑定层的自检：数值正确性、C-09 三条语义接缝、失败语义、两段式（Ask）
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **R1 零第三方依赖**：只用标准库（`ctypes` / `decimal` / `argparse` / `sys` …）。

   **R2 容差必须有来源**（03 篇 §8 范式 8：`tolSrc`）：本脚本的数值判据**不用**
   "拍脑袋的 1e-9"，而是用**库自己给出的 `XmErrBound`**（按 **D-22** 取宽松者
   `max(abs, rel·|值|)`）⇒ 容差来源 = 冻结契约本身。另加**参考值自身误差项**
   （ζ(2) 的参考值由 π 的 ≥100 位十进制真值串用 `decimal` 算出 ⇒ 其误差
   ≤ 1e-95，逐条标注）。

   **R3 与"直接 ctypes 调用"逐位一致**：每个数值断言都用**同一入口**的裸 ctypes
   调用再算一遍 ⇒ 两者必须**逐位相同**（用 `float.hex()` 比，不比十进制打印）。
   ⇒ 这一条排除的是"Python 封装层自己改了值"的可能。

   **R4 C-09 三条语义接缝各有断言**：① 只读借用 = **零拷贝**（产出视图的元素
   基址落在源缓冲区间内）；② 值语义 = **副本**（改副本不影响源缓冲）；③ 写入
   请求**恒被拒**（抛异常 + 底层返回 `XM_UNSUPPORTED`）。

   **R5 失败语义**：四个状态码（`XM_BAD_PARAM` / `XM_DOMAIN` / `XM_OVERFLOW` /
   `XM_UNSUPPORTED`）各自的**异常类型**与**出参不被写**（失败路径出参逐字节未变，
   22 篇 §3.1）。

   **R6 退出码**：全部断言通过 ⇒ **0**；任一失败 ⇒ **1**（**不含**"跳过"档：
   跑不了 ≠ 通过）。
依赖:   同仓 tools/python/xmath（仅标准库）
导出:   CLI：selfcheck.py [--list] [--quiet]
不变量: 1) 自检不写仓库任何被跟踪文件；
        2) 数值判据的容差来源写在输出里（可复核）。
线程:   单线程（离线自检）
变更:
   2026-10-25  rev1  初版（28 篇 Q-01 裁定：零依赖 ctypes 绑定层）。
==============================================================================*/
"""

import argparse
import ctypes
import decimal
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# ⚠ 自检**不落 `__pycache__`**（源码树清洁）⇒ 在 import 之前关掉字节码缓存写入。
sys.dont_write_bytecode = True

import xmath  # noqa: E402
from xmath import _core, coverage  # noqa: E402

# ═══════════════════════════════════════════════════════════════════════════════
# 断言台账
# ═══════════════════════════════════════════════════════════════════════════════


class Checker(object):
    """极简断言台账（计数 + 失败清单；**不引入第三方测试框架**）。"""

    def __init__(self, quiet=False):
        self.total = 0
        self.failed = 0
        self.failures = []
        self.quiet = quiet

    def check(self, name, ok, detail=""):
        self.total += 1
        if ok:
            if not self.quiet:
                print("  [PASS] %s%s" % (name, ("  — " + detail) if detail else ""))
        else:
            self.failed += 1
            self.failures.append((name, detail))
            print("  [FAIL] %s%s" % (name, ("  — " + detail) if detail else ""))
        return bool(ok)

    def section(self, title):
        if not self.quiet:
            print("\n== %s ==" % title)


def _bits(value):
    """float 的位模式串（用于**逐位**比较，不比十进制打印）。"""
    return float(value).hex()


def _pi_reference():
    """用**库自己的 π 十进制真值串**算 π²/6（参考值的误差 ≤ 1e-95）。

    @note 来源：`XmSpecial_ConstPi` 的 `digits` 字段是"≥ 100 位有效数字"的十进制
       真值串（include/XMath/Special/Constants.h）⇒ 用 `decimal` 在 130 位精度下
       算 π²/6 ⇒ 参考值自身的截断误差 ≲ 1e-128，可忽略（输出里如实标注）。
    """
    const = xmath.const_pi()
    ctx = decimal.getcontext()
    old_prec = ctx.prec
    ctx.prec = 130
    try:
        pi = decimal.Decimal(const.digits)
        return pi * pi / decimal.Decimal(6)
    finally:
        ctx.prec = old_prec


# ═══════════════════════════════════════════════════════════════════════════════
# 断言分组
# ═══════════════════════════════════════════════════════════════════════════════


def check_load(chk):
    """A 组：共享库加载与符号面。"""
    chk.section("A 共享库加载与符号面")
    _core.library()  # 触发懒加载（导入期不加载，见 _core 的 R3）
    path = _core.library_path()
    chk.check("A1 共享库已加载", path is not None, "路径：%s" % path)
    missing = _core.missing_symbols()
    chk.check("A2 绑定面无缺失符号", missing == (), "缺失：%s" % (list(missing),))
    version = xmath.version()
    chk.check("A3 版本三元组可读",
              isinstance(version, tuple) and len(version) == 3
              and all(isinstance(v, int) for v in version), "version=%r" % (version,))
    caps = xmath.capabilities()
    chk.check("A4 能力集可读且 f64 档在位",
              caps.get("tier_f64") == 1, "caps=%r" % (caps,))
    info = xmath.build_info()
    chk.check("A5 构建信息可读（ABI 版本与浮点策略）",
              isinstance(info.get("abi_version"), int)
              and info.get("fp_policy") in (0, 1),
              "abi_version=%r fp_policy=%r build_type=%r"
              % (info.get("abi_version"), info.get("fp_policy"),
                 info.get("build_type")))


def check_numeric(chk):
    """B 组：数值正确性（**容差来源 = 库自己的 XmErrBound**，D-22 max 口径）。"""
    chk.section("B 数值正确性（容差来源：库给出的 XmErrBound，D-22 max 口径）")

    value, err, cert = xmath.gamma(5.0)
    tol = err.effective(value)
    chk.check("B1 gamma(5) = 24（容差 = 库自己的误差界）",
              abs(value - 24.0) <= tol,
              "value=%r tol=%r（tolSrc = XmErrBound，D-22 max(abs, rel·|值|)）" % (value, tol))
    chk.check("B2 gamma(5) 的误差界恰为 {0,0}（Γ(5)=24 精确可表示 ⇒ 可判定为精确）",
              err.abs == 0.0 and err.rel == 0.0,
              "err=(%r, %r)" % (err.abs, err.rel))
    chk.check("B3 gamma(5) 的可判定性为 UNVERIFIED（该入口**不产出** XmCert ⇒ 如实报默认态）",
              cert == xmath.Cert.UNVERIFIED, "cert=%s" % xmath.Cert.name_of(cert))

    value, err, cert = xmath.erf(0.0)
    tol = err.effective(value)
    chk.check("B4 erf(0) = 0（容差 = 库自己的误差界）",
              abs(value - 0.0) <= tol,
              "value=%r tol=%r（tolSrc = XmErrBound）" % (value, tol))

    value, err, cert = xmath.zeta(2.0)
    ref = _pi_reference()
    ref_tol = decimal.Decimal("1e-95")
    tol = err.effective(value)
    diff = abs(decimal.Decimal(repr(value)) - ref)
    chk.check("B5 zeta(2) = π²/6（容差 = 库自己的误差界 + 参考值自身误差 1e-95）",
              diff <= decimal.Decimal(repr(tol)) + ref_tol,
              "value=%r |value-π²/6|=%s tol=%r（tolSrc = XmErrBound + π 真值串参考误差）"
              % (value, diff, tol))
    chk.check("B6 zeta(2) 的误差界非零（π²/6 无理 ⇒ f64 必有舍入 ⇒ 不得声明为精确）",
              not err.is_exact, "err=(%r, %r)" % (err.abs, err.rel))


def check_bitwise(chk):
    """C 组：与"直接 ctypes 调同一入口"的读数**逐位一致**。"""
    chk.section("C 与直接 ctypes 调用逐位一致（float.hex 比对）")
    for label, symbol, arg, functional_value in (
            ("gamma(5)", "XmSpecial_Gamma", 5.0, xmath.gamma(5.0)),
            ("erf(0)", "XmSpecial_Erf", 0.0, xmath.erf(0.0)),
            ("zeta(2)", "XmSpecial_Zeta", 2.0, xmath.zeta(2.0)),
    ):
        raw_value = ctypes.c_double(0.0)
        raw_err = _core.XmErrBoundC()
        status = getattr(_core, symbol)(arg, ctypes.byref(raw_value),
                                        ctypes.byref(raw_err))
        chk.check("C %s 裸 ctypes 返回 XM_OK" % label, status == _core.XM_OK,
                  "status=%d" % status)
        chk.check("C %s 值逐位一致" % label,
                  _bits(raw_value.value) == _bits(functional_value.value),
                  "raw=%s func=%s" % (_bits(raw_value.value),
                                     _bits(functional_value.value)))
        chk.check("C %s 误差界逐位一致" % label,
                  _bits(raw_err.abs) == _bits(functional_value.err.abs)
                  and _bits(raw_err.rel) == _bits(functional_value.err.rel),
                  "raw=(%r,%r) func=(%r,%r)" % (raw_err.abs, raw_err.rel,
                                                functional_value.err.abs,
                                                functional_value.err.rel))


def check_seams(chk):
    """D 组：C-09 三条语义接缝（零拷贝 / 值语义副本 / 写入恒拒）。"""
    chk.section("D C-09 语义接缝（Q-01 裁定的三条）")
    view = xmath.make_view([1.0, 2.0, 3.0, 4.0], dims=(2, 2))
    lease = xmath.lease_readonly(view)
    span = view.buffer_span
    addr = lease.view.data_address
    chk.check("D1 只读借用 = 零拷贝（产出视图基址落在源缓冲区间内）",
              lease.is_zero_copy,
              "源区间=%r 产出基址=%r" % (span, addr))
    chk.check("D2 只读借用 = 零拷贝（产出视图与源视图共享同一元素基址）",
              addr == view.data_address,
              "src=%r borrowed=%r" % (view.data_address, addr))
    chk.check("D3 租约本身合规（XmPlatform_BindingCheckLease 返回 XM_OK）",
              lease.check_lease() is True)

    before = bytes(view._buffer)
    chk.check("D3b 元素总数可读（XmPlatform_ArrayElementCount）",
              view.element_count() == 4, "count=%d" % view.element_count())
    copy, copy_err = xmath.value_copy(view)
    chk.check("D4 值语义 = 副本（长度等于源字节数）",
              len(copy) == view.byte_size(),
              "copy=%d bytes src=%d bytes" % (len(copy), view.byte_size()))
    copy[0] = 0xFF
    chk.check("D5 值语义 = 副本（改动副本不影响源缓冲，逐字节未变）",
              bytes(view._buffer) == before)
    chk.check("D6 值语义副本按位精确 ⇒ 误差界恒为 {0,0}",
              copy_err.abs == 0.0 and copy_err.rel == 0.0,
              "err=(%r, %r)" % (copy_err.abs, copy_err.rel))

    rejected = False
    try:
        xmath.request_write(lease)
    except xmath.WriteRequestRejected as exc:
        rejected = True
        detail = str(exc)
    chk.check("D7 写入请求恒被拒（绑定层抛异常）", rejected, detail if rejected else "")
    raw = _core.XmPlatform_BindingRequestWrite(ctypes.byref(lease.lease))
    chk.check("D8 写入请求恒被拒（底层 C 入口返回 XM_UNSUPPORTED）",
              raw == _core.XM_UNSUPPORTED, "status=%d" % raw)


def check_failures(chk):
    """E 组：失败语义（四码的异常类型 + **出参不被写**）。"""
    chk.section("E 失败语义（异常类型 + 出参不被写，22 篇 §3.1）")

    cases = (
        ("XM_BAD_PARAM", lambda: xmath.gamma(float("nan")), xmath.XmBadParamError,
         "gamma(NaN)：NaN 入参判坏参数（03 篇 §5.1）"),
        ("XM_DOMAIN", lambda: xmath.gamma(-1.0), xmath.XmDomainError,
         "gamma(-1)：非正整数处判值域外"),
        ("XM_DOMAIN", lambda: xmath.zeta(1.0), xmath.XmDomainError,
         "zeta(1)：s=1 处的极点判值域外"),
    )
    for label, call, exc_type, why in cases:
        raised = None
        try:
            call()
        except Exception as exc:  # noqa: BLE001 —— 自检要如实记录异常类型
            raised = exc
        chk.check("E %s ⇒ %s" % (label, exc_type.__name__),
                  isinstance(raised, exc_type),
                  "%s（实得 %s）" % (why, type(raised).__name__ if raised else "无异常"))

    # 失败不写出参：哨兵填充 ⇒ 失败后逐字节未变
    sentinel_value = 1234.5
    sentinel_err = _core.XmErrBoundC()
    sentinel_err.abs = 7.0
    sentinel_err.rel = 9.0
    out_value = ctypes.c_double(sentinel_value)
    out_err = _core.XmErrBoundC()
    out_err.abs = sentinel_err.abs
    out_err.rel = sentinel_err.rel
    status = _core.XmSpecial_Gamma(float("nan"), ctypes.byref(out_value),
                                   ctypes.byref(out_err))
    chk.check("E 失败码为 XM_BAD_PARAM（gamma(NaN)）", status == _core.XM_BAD_PARAM,
              "status=%d" % status)
    chk.check("E 失败不写值出参（哨兵值未变）",
              _bits(out_value.value) == _bits(sentinel_value),
              "value=%r" % out_value.value)
    chk.check("E 失败不写误差界出参（哨兵值未变）",
              _bits(out_err.abs) == _bits(7.0) and _bits(out_err.rel) == _bits(9.0),
              "err=(%r, %r)" % (out_err.abs, out_err.rel))

    # XM_OVERFLOW：两段式的 E1 —— 溢出必须写需求数
    handle = xmath.bigint_from_i64(-1234567890123456789)
    try:
        length = ctypes.c_size_t(0)
        buf = ctypes.create_string_buffer(1)
        ctypes.memset(buf, 0x41, 1)
        status = _core.XmBigInt_ToStr(handle, buf, 1, ctypes.byref(length))
        chk.check("E XM_OVERFLOW：cap 不足时返回 XM_OVERFLOW",
                  status == _core.XM_OVERFLOW, "status=%d" % status)
        chk.check("E XM_OVERFLOW：**必须**写需求数（22 篇 §3.1 的 E1）",
                  length.value == 20, "需求长度=%d（实测口径）" % length.value)
        chk.check("E XM_OVERFLOW：库**未**写前缀（哨兵字节未变）",
                  buf.raw[:1] == b"A", "buf[0]=%r" % buf.raw[:1])
    finally:
        xmath.bigint_release(handle)


def check_two_stage(chk):
    """F 组：两段式（Ask）—— 自动扩容重试 + 前缀处置。"""
    chk.section("F 两段式（Ask）模式")
    handle = xmath.bigint_from_i64(-1234567890123456789)
    try:
        text = xmath.bigint_to_str(handle)
        chk.check("F1 bigint_to_str 结果正确", text == "-1234567890123456789",
                  "text=%r" % text)

        zero = xmath.bigint_to_str_detailed(handle, initial_cap=0)
        chk.check("F2 容量查询（cap=0）后自动填充（attempts ≥ 2，overflow_retries = 0）",
                  zero.diagnostics.attempts >= 2 and zero.diagnostics.overflow_retries == 0,
                  "%r" % (zero.diagnostics,))

        small = xmath.bigint_to_str_detailed(handle, initial_cap=1)
        chk.check("F3 容量不足 ⇒ 自动扩容重试（overflow_retries ≥ 1）",
                  small.diagnostics.overflow_retries >= 1,
                  "%r" % (small.diagnostics,))
        chk.check("F4 溢出那次的前缀被**如实暴露**（prefix_discarded = True）",
                  small.diagnostics.prefix_discarded is True,
                  "%r" % (small.diagnostics,))
        chk.check("F5 扩容路径与直填路径的字节**完全一致**",
                  small.data == zero.data,
                  "%r vs %r" % (small.data, zero.data))
    finally:
        xmath.bigint_release(handle)


def check_coverage(chk):
    """G 组：覆盖清单自报（与代码同源，不漂移）。"""
    chk.section("G 覆盖清单自报")
    declared = set(coverage.all_bound_symbols())
    listed = set(coverage.covered_symbols())
    chk.check("G1 覆盖清单里的入口都在绑定面内",
              listed.issubset(declared),
              "越界项：%s" % sorted(listed - declared))
    missing_in_code = sorted(name for name in coverage.BOUND_NOT_ASSERTED
                             if name not in declared)
    chk.check("G2「已绑但未断言」清单里的入口都在绑定面内",
              not missing_in_code, "越界项：%s" % missing_in_code)
    chk.check("G3 未覆盖清单每一项都有理由",
              all(reason.strip() for _, reason in coverage.NOT_COVERED),
              "未覆盖项 %d 条" % len(coverage.NOT_COVERED))
    chk.check("G4 已覆盖族 ≥ 10 族（覆盖面自述非空）",
              len(coverage.COVERED) >= 10, "族数=%d" % len(coverage.COVERED))
    asserted = coverage.asserted_symbols()
    chk.check("G5 严格口径自洽（已覆盖 + 已绑但未断言 = 已绑总数）",
              len(asserted) + len(coverage.BOUND_NOT_ASSERTED) == len(declared),
              "已覆盖 %d + 未断言 %d = 已绑 %d"
              % (len(asserted), len(coverage.BOUND_NOT_ASSERTED), len(declared)))


# ═══════════════════════════════════════════════════════════════════════════════
# 覆盖清单打印（--list）
# ═══════════════════════════════════════════════════════════════════════════════


def print_coverage():
    print("XMath Python ctypes 绑定层 —— 覆盖清单")
    print("（口径：已绑 = 绑定层暴露了入口；**已覆盖** = 已绑 **且** 自检里有断言；")
    print(" 「已绑但未断言」单列，**不计入已覆盖**）")
    print("")
    asserted = coverage.asserted_symbols()
    print("【已覆盖（严格口径）】%d 个入口" % len(asserted))
    for name in asserted:
        print("  · %s" % name)
    print("")
    print("【已绑但本波未逐条断言】（不计入「已覆盖」）")
    for name in coverage.BOUND_NOT_ASSERTED:
        print("  · %s" % name)
    print("")
    print("【已绑（按族分组）】")
    for family, symbols, note in coverage.COVERED:
        print("  · %s（%d 个入口）" % (family, len(symbols)))
        print("      %s" % ", ".join(symbols))
        print("      说明：%s" % note)
    print("")
    print("【未覆盖】（逐条 + 理由）")
    for item, reason in coverage.NOT_COVERED:
        print("  · %s" % item)
        print("      理由：%s" % reason)
    print("")
    print("【口径备注】")
    for note in coverage.COVERAGE_NOTES:
        print("  · %s" % note)
    return 0


# ═══════════════════════════════════════════════════════════════════════════════
# 入口
# ═══════════════════════════════════════════════════════════════════════════════


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="XMath Python ctypes 绑定层的零依赖自检")
    parser.add_argument("--list", action="store_true", help="打印覆盖清单后退出")
    parser.add_argument("--quiet", action="store_true", help="只输出失败与汇总")
    args = parser.parse_args(argv)

    if args.list:
        return print_coverage()

    chk = Checker(quiet=args.quiet)
    print("XMath Python ctypes 绑定层 —— 自检")
    try:
        check_load(chk)
        check_numeric(chk)
        check_bitwise(chk)
        check_seams(chk)
        check_failures(chk)
        check_two_stage(chk)
        check_coverage(chk)
    except xmath.XmLibraryError as exc:
        print("\n[FAIL] 共享库加载失败：%s" % exc)
        return 1

    print("\n——————————————————————————————————————————————")
    print("断言数 = %d，失败 = %d" % (chk.total, chk.failed))
    if chk.failed:
        print("失败清单：")
        for name, detail in chk.failures:
            print("  · %s%s" % (name, ("  — " + detail) if detail else ""))
        return 1
    print("自检通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
