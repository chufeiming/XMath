#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gates/nonl.py
模块:   门禁 G4（结构）/ 文本文件裸控制字节
职责:   仓内**文本文件**不得含裸控制字节（NUL 等）—— 裸 NUL 会让整篇文件被
        grep / ripgrep 判为 binary ⇒ 整篇被跳过 ⇒ 以 grep 输出为判据的检查**静默失效**
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **为什么要有这道门禁（28 篇 D-86）**：裸 NUL 字节让 `grep` / `ripgrep` 把整个文件
   判为 binary ⇒ 那些工具**只输出 "binary file matches" 而不吐行** ⇒ ⇒ **任何以
   grep 输出为判据的检查，在该文件上静默失效**（不是"红"，是"根本没看到"）。
   2026-10-24 实测两例：① 28 篇的 D-81 因一处真 NUL 而**对 ripgrep 整篇不可见**
   ⇒ 负责人一度误判「D-81 不存在」；② **同族复发**：26 篇的 A-149 行**本身就是
   「记录 28 篇那处裸 NUL」的那一行** ⇒ 写盘时把 `\x00` 字面量写成了**真 NUL**
   ⇒ ⇒ **记录缺陷的那一行自己制造了同一个缺陷** ⇒ 26 篇再次隐身。

   **判据（为什么这样定）**：
   ① **文本性判定用内容，不用扩展名** —— 「能否按 UTF-8 解码」是最自然、最稳健的
      文本/二进制分界：**含真 NUL 的 UTF-8 文本仍然解码成功**（NUL 是合法 UTF-8
      码点 U+0000）⇒ ⇒ **恰恰是本门禁要抓的那类文件不会因为含 NUL 而被跳过**
      ⇒ 而真正的二进制（`.a` / `.o` / 归档）解码失败 ⇒ 自动跳过 ⇒ 不误报。
      ⇒ 比「扩展名白名单」更稳健：新增文件类型时不会漏检，也不会误伤二进制。
   ② **强制文本扩展名白名单**：少数扩展名（源码 / 文档 / 脚本）**即便解码失败也
      仍然检查** ⇒ 防止「用非 UTF-8 编码伪装成二进制」绕过判据。
   ③ **允许的字节**：`\t`(0x09) / `\n`(0x0A) / `\r`(0x0D) ⇒ 其余 C0 控制字节与
      0x7F (DEL) 一律判红。
   ④ **扫描面**：仓根递归，排除 `build/` / `.git/` / `__pycache__/` ⇒ **不扫构建产物**。
依赖:   Python 3.8+（仅标准库 argparse/os/sys/tempfile/shutil）
导出:   CLI：nonl.py --root <源码根> [--selftest] [--negative-proof] [--json <路径>]
不变量: 1) 退出码 0=通过 / 1=判红 / 2=跳过（**未跑不等于通过**）/ 3=判据失效；
        2) 本门禁**只读**仓库文件（沙箱副本只落临时目录）；
        3) `--selftest` 必须同时含**阳性 / 阴性 / 保守**三组对照，缺一即失败；
        4) **本门禁不得改变任何既有门禁的读数**（只读、不改共享文件）；
        5) 二进制文件**不判红**（只跳过）⇒ 误报为零是硬要求。
线程:   单线程（离线工具）
变更:
   2026-10-24  rev1  初版（28 篇 D-86 的门禁候选落地：由「候选」升为真门禁 ——
                         同类缺陷**第二次复发**提供证据：26 篇的 A-149 行记录
                         28 篇那处 NUL 时自己写入了真 NUL ⇒ 记录缺陷的那一行
                         制造了同一个缺陷 ⇒ 「候选」不够 ⇒ 立为真门禁）。
==============================================================================*/
"""

import argparse
import json
import os
import shutil
import sys
import tempfile
from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

# ── 退出码（与 tools/README.md §2 的统一语义一致）────────────────────────────────
EXIT_PASS = 0
EXIT_FAIL = 1
EXIT_SKIP = 2
EXIT_USAGE = 3

# ── 扫描面 ─────────────────────────────────────────────────────────────────────
SKIP_DIRS = frozenset(("build", ".git", "__pycache__", ".probe", "node_modules"))

# 强制文本扩展名：即便 UTF-8 解码失败也仍然检查（防「伪装成二进制」绕过）
FORCE_TEXT_EXT = frozenset((
    ".md", ".txt", ".py", ".sh", ".c", ".h", ".hpp", ".cpp", ".cc", ".cxx",
    ".cmake", ".json", ".yml", ".yaml", ".ini", ".cfg", ".toml", ".dat",
    ".def", ".bat", ".ps1", ".in", ".am", ".ac", ".mk", ".gitignore",
    ".gitattributes",
))

# 允许出现的控制字节：TAB / LF / CR
ALLOWED_CTRL = frozenset((0x09, 0x0A, 0x0D))
DEL_BYTE = 0x7F


class Hit(NamedTuple):
    """一处裸控制字节。"""

    rel: str
    offset: int
    lineno: int
    byte: int
    snippet: str


class Report(NamedTuple):
    files_scanned: int
    files_binary_skipped: int
    bytes_scanned: int
    hits: Tuple[Hit, ...]
    skipped: Tuple[Tuple[str, str], ...]   # (相对路径, 跳过原因)


def is_forced_text(rel: str) -> bool:
    base = os.path.basename(rel)
    ext = os.path.splitext(base)[1].lower()
    if ext in FORCE_TEXT_EXT:
        return True
    # 无扩展名的已知文本文件
    return base in (".gitignore", ".gitattributes", "Makefile", "CMakeLists.txt")


def decode_probe(data: bytes) -> Optional[str]:
    """能按 UTF-8 解码 ⇒ 文本候选；失败 ⇒ 二进制（返回 None）。"""
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError:
        return None


def find_ctrl_bytes(data: bytes, rel: str) -> Tuple[List[Hit], bool]:
    """在**文本候选**数据里找裸控制字节。

    返回 (命中列表, 是否按二进制跳过)。
    """
    text = decode_probe(data)
    if text is None:
        if not is_forced_text(rel):
            return [], True        # 真二进制 ⇒ **跳过**（不判红）
        # 强制文本但解码失败 ⇒ **仍按字节扫**（只看控制字节，不解释编码）
        #   ⇒ 此时**不得**返回「跳过」，否则命中的字节会被 run_criterion 丢弃
    hits: List[Hit] = []
    raw = data
    for off, byte in enumerate(raw):
        if byte in ALLOWED_CTRL:
            continue
        if (0x00 <= byte < 0x20) or byte == DEL_BYTE:
            lineno = raw.count(b"\n", 0, off) + 1
            start = raw.rfind(b"\n", 0, off) + 1
            end = raw.find(b"\n", off)
            if end < 0:
                end = len(raw)
            snippet = raw[start:end].decode("utf-8", "replace")
            hits.append(Hit(rel, off, lineno, byte, snippet[:120]))
    return hits, False


def iter_files(root: str):
    for dirpath, dirs, files in os.walk(root):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
        for fn in sorted(files):
            yield os.path.join(dirpath, fn)


def run_criterion(root: str) -> Report:
    hits: List[Hit] = []
    skipped: List[Tuple[str, str]] = []
    n_files = 0
    n_bin = 0
    n_bytes = 0
    for full in iter_files(root):
        rel = os.path.relpath(full, root).replace(os.sep, "/")
        try:
            with open(full, "rb") as f:
                data = f.read()
        except OSError as exc:
            skipped.append((rel, "读不到: %s" % exc))
            continue
        n_files += 1
        n_bytes += len(data)
        if not data:
            continue
        h, binary = find_ctrl_bytes(data, rel)
        if binary:
            n_bin += 1
            skipped.append((rel, "二进制（非 UTF-8 可解码且非强制文本扩展名）⇒ 跳过"))
            continue
        hits.extend(h)
    return Report(n_files, n_bin, n_bytes, tuple(hits), tuple(skipped))


def decide_exit(rep: Report) -> int:
    if rep.files_scanned == 0:
        return EXIT_SKIP
    if rep.hits:
        return EXIT_FAIL
    return EXIT_PASS


def format_report(rep: Report, max_list: int) -> str:
    lines: List[str] = []
    lines.append("nonl: 仓内文本文件的裸控制字节（NUL 等）—— 28 篇 D-86")
    lines.append("  扫描面：文件 %d 个（%d 字节）｜按二进制跳过 %d 个｜跳过条目 %d 条"
                 % (rep.files_scanned, rep.bytes_scanned, rep.files_binary_skipped,
                    len(rep.skipped)))
    lines.append("  判定：裸控制字节 **%d 处**（允许 TAB / LF / CR）" % len(rep.hits))
    for h in rep.hits[:max_list]:
        lines.append("    %s:%d（偏移 %d）字节 0x%02X —— %s"
                     % (h.rel, h.lineno, h.offset, h.byte, h.snippet.strip()))
    if len(rep.hits) > max_list:
        lines.append("    …… 另有 %d 处未逐条打印" % (len(rep.hits) - max_list))
    if rep.hits:
        lines.append("  裸控制字节会让 grep / ripgrep 把整篇判为 binary ⇒ 整篇被跳过 ⇒")
        lines.append("  以 grep 输出为判据的检查在该文件上**静默失效**（不是红，是没看到）")
    return "\n".join(lines)


def report_to_json(rep: Report) -> str:
    data = {
        "files_scanned": rep.files_scanned,
        "files_binary_skipped": rep.files_binary_skipped,
        "bytes_scanned": rep.bytes_scanned,
        "hits": [{"file": h.rel, "offset": h.offset, "line": h.lineno,
                  "byte": h.byte, "snippet": h.snippet} for h in rep.hits],
        "skipped": [{"file": f, "reason": r} for f, r in rep.skipped],
        "exit_code": decide_exit(rep),
        "note": "裸控制字节 ⇒ grep/ripgrep 判 binary ⇒ 整篇对 grep 类判据不可见。",
    }
    return json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True)


# ── 判据自测（阳性 / 阴性 / 保守 三组对照）───────────────────────────────────────
def selftest() -> int:
    errs: List[str] = []

    def expect(cond: bool, msg: str):
        if not cond:
            errs.append(msg)

    with tempfile.TemporaryDirectory(prefix="xmath_nonl_") as tmp:
        # ① 阳性对照：含真 NUL 的文本 ⇒ 必须命中
        p1 = os.path.join(tmp, "doc.md")
        with open(p1, "wb") as f:
            f.write(b"line1\nline2 with NUL \x00 inside\nline3\n")
        rep1 = run_criterion(tmp)
        expect(len(rep1.hits) == 1,
               "阳性对照：含真 NUL 的文本必须恰有 1 处命中（实际 %d）" % len(rep1.hits))
        expect(rep1.hits and rep1.hits[0].byte == 0x00,
               "阳性对照：命中字节必须是 0x00")
        expect(rep1.hits and rep1.hits[0].lineno == 2,
               "阳性对照：命中行号必须是 2（实际 %s）"
               % (rep1.hits[0].lineno if rep1.hits else "?"))
        expect(decide_exit(rep1) == EXIT_FAIL,
               "阳性对照：含 NUL 时必须判红（rc=1）")

        # ② 阴性对照：干净文本 ⇒ 必须零命中
        p2 = os.path.join(tmp, "clean.md")
        with open(p2, "wb") as f:
            f.write("clean text\n\ttab ok\r\nCRLF ok\n".encode("utf-8"))
        rep2 = run_criterion(tmp)
        clean_hits = [h for h in rep2.hits if h.rel == "clean.md"]
        expect(not clean_hits,
               "阴性对照：干净文本（含 TAB/CR/LF）必须零命中（实际 %d）" % len(clean_hits))

        # ③ 保守对照：真二进制 ⇒ 跳过、不判红（零误报是硬要求）
        p3 = os.path.join(tmp, "blob.bin")
        with open(p3, "wb") as f:
            f.write(bytes([0x00, 0x01, 0xFF, 0x00, 0xFE]) * 64)
        rep3 = run_criterion(tmp)
        bin_hits = [h for h in rep3.hits if h.rel == "blob.bin"]
        expect(not bin_hits,
               "保守对照：真二进制必须跳过不判红（实际 %d 处命中）" % len(bin_hits))
        expect(any(f == "blob.bin" for f, _ in rep3.skipped),
               "保守对照：真二进制必须出现在跳过清单里")

        # ④ 强制文本扩展名：解码失败也仍检查（防伪装成二进制）
        p4 = os.path.join(tmp, "forced.md")
        with open(p4, "wb") as f:
            f.write(b"bad utf8 \xff\xfe plus NUL \x00 end\n")
        rep4 = run_criterion(tmp)
        forced_hits = [h for h in rep4.hits if h.rel == "forced.md"]
        expect(len(forced_hits) == 1,
               "防伪装对照：强制文本扩展名即便解码失败也必须查 NUL（实际 %d）"
               % len(forced_hits))

        # ⑤ 扫描面为空 ⇒ SKIPPED（未跑 ≠ 通过）
        with tempfile.TemporaryDirectory(prefix="xmath_nonl_empty_") as tmp2:
            rep_empty = run_criterion(tmp2)
            expect(decide_exit(rep_empty) == EXIT_SKIP,
                   "扫描面对照：空树必须给 SKIPPED（rc=2），不得给通过")
            expect(rep_empty.files_scanned == 0,
                   "扫描面对照：空树不得扫到任何文件")

    if errs:
        print("nonl --selftest FAIL: %d 条不成立" % len(errs))
        for e in errs:
            print("  - %s" % e)
        return EXIT_FAIL
    print("nonl --selftest OK（阳性 / 阴性 / 保守 / 防伪装 / 扫描面 五组对照全 PASS）")
    return EXIT_PASS


def negative_proof(root: str) -> int:
    """量具负向自证：副本沙箱上注入一处真 NUL ⇒ 必转红 ⇒ 复原 ⇒ 回绿。"""
    with tempfile.TemporaryDirectory(prefix="xmath_nonl_neg_") as tmp:
        dst = os.path.join(tmp, "tree")
        shutil.copytree(root, dst, ignore=shutil.ignore_patterns(
            "build", ".git", "__pycache__"))
        target = os.path.join(dst, "txt", "XMath")
        if not os.path.isdir(target):
            print("nonl --negative-proof: 副本里没有 txt/XMath \u21d2 无法注入")
            return EXIT_USAGE
        victims = [os.path.join(target, f) for f in sorted(os.listdir(target))
                   if f.endswith(".md")]
        if not victims:
            print("nonl --negative-proof: 副本里没有 .md \u21d2 无法注入")
            return EXIT_USAGE
        victim = victims[0]
        before = open(victim, "rb").read()
        try:
            with open(victim, "wb") as f:
                f.write(before + b"\nprobe NUL \x00 injected\n")
            rep_bad = run_criterion(dst)
            bad_hits = [h for h in rep_bad.hits if h.rel.startswith("txt/XMath/")]
            if not bad_hits:
                print("nonl --negative-proof FAIL: 注入真 NUL 后仍零命中 \u21d2 判据无牙")
                return EXIT_FAIL
            print("nonl --negative-proof: 注入后命中 %d 处 \u21d2 判据咬合 OK" % len(bad_hits))
        finally:
            with open(victim, "wb") as f:
                f.write(before)
        rep_good = run_criterion(dst)
        if rep_good.hits:
            print("nonl --negative-proof FAIL: 复原后仍有 %d 处命中" % len(rep_good.hits))
            return EXIT_FAIL
        print("nonl --negative-proof: 复原后零命中 \u21d2 回绿 OK")
    return EXIT_PASS


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="XMath 门禁：仓内文本文件不得含裸控制字节（28 篇 D-86）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（阳性 / 阴性 / 保守 三组对照）")
    ap.add_argument("--negative-proof", action="store_true",
                    help="量具负向自证：在副本沙箱上注入真 NUL => 转红 => 复原 => 回绿")
    ap.add_argument("--json", default="", metavar="PATH",
                    help="把完整读数写成 JSON")
    ap.add_argument("--max-list", type=int, default=50,
                    help="报表里逐条打印的条数上限（默认 50）")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()
    if args.negative_proof:
        return negative_proof(args.root)

    root = args.root
    if not os.path.isdir(root):
        print("nonl: 根目录不存在: %s" % root)
        return EXIT_USAGE
    rep = run_criterion(root)
    print(format_report(rep, args.max_list))
    if args.json:
        try:
            with open(args.json, "w", encoding="utf-8", newline="\n") as f:
                f.write(report_to_json(rep))
                f.write("\n")
            print("nonl: 完整读数已写入 %s" % args.json)
        except OSError as exc:
            print("ERROR: 写 JSON 失败: %s" % exc)
            return EXIT_USAGE
    rc = decide_exit(rep)
    if rc == EXIT_FAIL:
        print("nonl FAIL: %d 处裸控制字节（裸 NUL 会让整篇对 grep 类判据不可见）"
              % len(rep.hits))
        return EXIT_FAIL
    if rc == EXIT_SKIP:
        print("nonl SKIPPED: 扫描面为空 —— 未跑不等于通过")
        return EXIT_SKIP
    print("nonl PASS: 扫描 %d 个文件（%d 字节）零裸控制字节；按二进制跳过 %d 个"
          % (rep.files_scanned, rep.bytes_scanned, rep.files_binary_skipped))
    return EXIT_PASS


if __name__ == "__main__":
    sys.exit(main())
