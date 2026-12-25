#!/usr/bin/env python
# -*- coding: utf-8 -*-
# 留存判定: 可复用 | 每次改稿后跑一次，把"改动是否引入新错误"从人工抽查变成固定闸门 | 对应技能: 交付前自检闸门 / 学术稿件审核
# 用法:
#   python scripts/check_manuscript.py --md "02-最终交付/【1206】正文V19.2.md" \
#       --docx "投稿材料包/npjPrecisionOncology/02-正文MainText/【1206】正文V19.2投稿稿.docx" \
#       [--baseline-docx "02-最终交付/历史版本/上一版.docx"]
# 退出码: 0 全 PASS；1 有 FAIL（可直接接 CI / 手工流水线）
"""改稿后的机械一致性闸门。五项：

A 数字多重集   与上一版 docx 比对，双向差集必须为空（防止改语言时动了数字）
B 引文完整性   正文 [^N] 标记与 [^N]: 定义一一对应，无孤儿、无悬空
C 交叉引用     Table S1–S9 / Fig. S1–S9 / Fig. 1–9 的每次提及都要有对应对象
D docx 与 md   表格数、段落数、`**` 残留、摘要/参考文献存在性
E 参考文献数   正文定义条数与 Cover Letter 声称条数一致（需人工填 cover 值）

只做机械比对，不做语义判断——语义仍须人读。
"""
import argparse, re, sys
from collections import Counter

def read_md(path):
    t = open(path, encoding='utf-8').read()
    return t, re.sub(r'^>.*$', '', t, flags=re.M)   # 去版本注释块

def docx_text(path):
    import docx
    d = docx.Document(path)
    body = '\n'.join(p.text for p in d.paragraphs)
    cells = '\n'.join(c.text for t in d.tables for r in t.rows for c in r.cells)
    return d, body + '\n' + cells

def nums(t):
    return Counter(re.findall(r'\d+(?:[.,]\d+)?', t))

def parse_allow(s):
    """Parse an allowance string into a Counter (multiplicity preserved).
    2026-12-25: semicolons may be used instead of commas so that thousands-
    separated numbers such as 9,186 or 2,000 can be declared verbatim."""
    if not s:
        return Counter()
    sep = ';' if ';' in s else ','
    return Counter(x.strip() for x in s.split(sep) if x.strip())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--md', required=True)
    ap.add_argument('--docx', required=True)
    ap.add_argument('--baseline-docx', default=None)
    ap.add_argument('--refs-claimed', type=int, default=None, help='Cover Letter 声称的参考文献条数')
    ap.add_argument('--allow-additions', action='store_true',
                    help='本版为“只增不改”的内容扩充（新增段落/新表）。仅当"丢失"为空时放行，'
                         '因为零丢失即证明没有既有数字被替换；新增项会被计数并打印。')
    ap.add_argument('--allow-added', default=None,
                    help='本次有意新增的数字/编号，逗号分隔（如回填 DOI: "10.5281,24887869,1.4"）。'
                         '只抵扣"新增"，"丢失"永不放行。')
    ap.add_argument('--allow-removed', default=None,
                    help='本次有意删除的数字/编号，逗号分隔。删除比新增更危险（读者不会注意到少了什么），'
                         '因此不留通配、必须逐项申报；未申报的删除一律 FAIL。')
    a = ap.parse_args()

    md_raw, md = read_md(a.md)
    d, dtext = docx_text(a.docx)
    fails = []

    # A 数字多重集（与上一版 docx 比；无基线则只报数量）
    if a.baseline_docx:
        _, btext = docx_text(a.baseline_docx)
        only_md, only_base = nums(md) - nums(btext), nums(btext) - nums(md)
        # 2026-12-25: Counter(list) instead of Counter(dict) so that a value
        # changed in two places (e.g. Results + Table S3) can be declared twice;
        # the old comprehension collapsed duplicates to a cap of 1.
        allowed = parse_allow(a.allow_added)
        waived = +Counter({k: min(v, allowed.get(k, 0)) for k, v in only_md.items()})
        only_md = only_md - waived
        allowed_rm = parse_allow(a.allow_removed)
        waived_rm = +Counter({k: min(v, allowed_rm.get(k, 0)) for k, v in only_base.items()})
        only_base = only_base - waived_rm
        if not only_base and (only_md == Counter() or a.allow_additions):
            note = f'（已声明抵扣 {dict(waived)}）' if waived else ''
            if waived_rm:
                note += f'（已声明删除 {dict(waived_rm)}）'
            if only_md:
                note += f'（只增不改：新增 {sum(only_md.values())} 个数字，零丢失）'
            print(f'A 数字多重集  PASS  {sum(nums(md).values())} 个数字{note}')
        elif only_md or only_base:
            fails.append(f'A 数字差异: 新增 {dict(only_md)} / 丢失 {dict(only_base)}')
            print(f'A 数字多重集  FAIL  新增 {dict(only_md)} 丢失 {dict(only_base)}')
        else:
            note = f'（已声明抵扣 {dict(waived)}）' if waived else ''
            print(f'A 数字多重集  PASS  {sum(nums(md).values())} 个数字全等{note}')
    else:
        print(f'A 数字多重集  SKIP  未给基线（当前 {sum(nums(md).values())} 个数字）')

    # B 引文完整性
    cites = re.findall(r'\[\^(\d+)\]', md)
    defs = re.findall(r'^\[\^(\d+)\]:', md, re.M)
    dangling = sorted(set(cites) - set(defs), key=int)
    orphan = sorted(set(defs) - set(cites), key=int)
    if dangling or orphan:
        fails.append(f'B 引文: 悬空 {dangling} / 孤儿 {orphan}')
        print(f'B 引文完整性  FAIL  悬空 {dangling} 孤儿 {orphan}')
    else:
        print(f'B 引文完整性  PASS  {len(cites)} 处标记 / {len(defs)} 条定义')

    # C 交叉引用
    # Supplementary and main figures are kept in separate key spaces.  A shared
    # "4" let a defined Fig. 4 satisfy a reference to Fig. S4, so the check passed
    # on a manuscript that cited a supplementary figure with no legend.
    need_s = set(re.findall(r'(?:Fig\.|Supplementary Figure) S(\d)', md))
    need_m = set(re.findall(r'Fig\. (\d)', md))
    have_s = set(re.findall(r'\*\*(?:Fig\. S|Supplementary Figure S)(\d)\.', md))
    have_m = set(re.findall(r'\*\*Fig\. (\d)\.', md))
    miss = ([f'Fig. S{x}' for x in sorted(need_s - have_s, key=int)] +
            [f'Fig. {x}' for x in sorted(need_m - have_m, key=int)] +
            [f'Table S{x}' for x in sorted(set(re.findall(r'Table S(\d)', md)) -
                                            set(re.findall(r'\*\*Table S(\d)\.', md)), key=int)])
    if miss:
        fails.append(f'C 交叉引用: 无定义 {miss}')
        print(f'C 交叉引用    FAIL  无定义 {miss}')
    else:
        tabs = sorted(set(re.findall(r'Table S(\d)', md)), key=int)
        figs = ([f'{x}' for x in sorted(need_m, key=int)] +
                [f'S{x}' for x in sorted(need_s, key=int)])
        print(f'C 交叉引用    PASS  表 S{tabs} / 图 {figs}')

    # D docx 结构
    bad = sum(1 for t in d.tables for r in t.rows for c in r.cells if '**' in c.text)
    flags = []
    if bad: flags.append(f'{bad} 个单元格残留 **')
    for k in ('ABSTRACT', 'REFERENCES', 'DATA AVAILABILITY'):
        if k not in dtext: flags.append(f'docx 缺 {k}')
    if len(d.tables) == 0: flags.append('docx 无表格')
    if flags:
        fails.append('D docx: ' + '; '.join(flags))
        print('D docx 结构   FAIL  ' + '; '.join(flags))
    else:
        print(f'D docx 结构   PASS  {len(d.tables)} 表 / {len(d.paragraphs)} 段 / ** 残留 0')

    # E 参考文献条数
    if a.refs_claimed is not None:
        ok = len(defs) == a.refs_claimed
        print(f'E 文献条数    {"PASS" if ok else "FAIL"}  正文 {len(defs)} / 声称 {a.refs_claimed}')
        if not ok: fails.append(f'E 文献条数 {len(defs)} vs 声称 {a.refs_claimed}')

    print('\n' + ('ALL CHECKS PASSED' if not fails else f'{len(fails)} 项失败'))
    return 0 if not fails else 1

if __name__ == '__main__':
    sys.exit(main())
