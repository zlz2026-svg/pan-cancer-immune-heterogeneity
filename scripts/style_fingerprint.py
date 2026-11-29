#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
style_fingerprint.py -- 英文期刊文风指纹：语料 vs 我的稿

为什么需要它
------------
本项目 V6 曾按 4 篇顶刊"降 AI 味"，但只改了 4 句、12 行 diff，且没有留下任何
可复现的风格依据。技能侧的 academic-humanizer 支持"给范文就先读再模仿"
(SKILL.md:177-182)，但那是模型阅读，不落盘、不可量化、跨会话即失。

这个脚本把"感觉像不像"变成六组可比数字：句长分布、句首连接词、被动率、
hedge/booster 密度、高频三词组、段均句数。零第三方依赖。

用法
----
    python scripts/style_fingerprint.py \
        --corpus references/PDF文本提取/41339542_Zhao_2025.txt \
        --corpus references/PDF文本提取/40773142_Hitscherich_2025.txt \
        --corpus references/PDF文本提取/Jiao_2026_TOP2A_DiscoverOncol.txt \
        --draft "02-最终交付/【1129】正文V18.md" \
        --out-dir results/

输出
----
    results/style_profile.json   机器可读，含 corpus / draft / delta
    results/风格备忘.md          人可读，含逐项差异与"该不该改"的判断

边界
----
只统计，不改稿。数字/引文/结论一律不参与判断：本脚本读的是句子外形，
不读论证内容。delta 是提示，不是标准——样本只有 3-4 篇，不能拿它机械对齐。
"""

import argparse
import json
import os
import re
import statistics as st
from collections import Counter

# ---------------------------------------------------------------- 切句
ABBREV = {"e.g", "i.e", "fig", "figs", "vs", "et al", "ref", "no", "approx",
          "dr", "prof", "sec", "eq", "tab", "suppl", "ca", "cf", "resp"}
SENT_END = re.compile(r"(?<=[.!?])\s+(?=[A-Z0-9(\[])")
REF_HEAD = re.compile(r"\n\s*(references|reference list|bibliography|literature cited)\s*\n",
                      re.IGNORECASE)


def strip_references(text: str) -> str:
    """截掉参考文献之后的部分——引文句长和 3-gram 会污染统计。"""
    m = REF_HEAD.search(text)
    if m and m.start() > len(text) * 0.35:      # 只在靠后时截，避免误伤正文开头的词
        return text[:m.start()]
    return text


LIGATURES = {"\ufb01": "fi", "\ufb02": "fl", "\ufb00": "ff", "\ufb03": "ffi",
             "\ufb04": "ffl", "\ufb05": "st", "\ufb06": "st"}


def clean(text: str) -> str:
    text = re.sub(r"-\n", "", text)              # 断行连字符
    # PDF 提取常把 ligature 与前面的字母拆开（"identi ﬁed"），先拼回再替换，
    # 否则一个词被算成两个词，句长基线整体偏大。
    for lig, rep in LIGATURES.items():
        text = re.sub(r"(?<=\w)\s+" + re.escape(lig), lig, text)
        text = text.replace(lig, rep)
    text = re.sub(r"\s+", " ", text)
    return text.strip()


def split_sents(text: str):
    out = []
    for chunk in SENT_END.split(text):
        s = chunk.strip()
        if len(s) < 25:
            continue
        head = s.split()[0].rstrip(".").lower()
        if head in ABBREV:
            continue
        if not re.search(r"[a-z]{3}", s):        # 表格行、图注残片
            continue
        out.append(s)
    return out


def sentences_to_paragraphs(text: str):
    paras = [p.strip() for p in re.split(r"\n\s*\n", text) if len(p.strip()) > 120]
    return paras


# ---------------------------------------------------------------- 指标
CONNECTIVES = ["however", "furthermore", "moreover", "therefore", "thus",
               "in contrast", "by contrast", "additionally", "in addition",
               "consequently", "nevertheless", "similarly", "conversely",
               "accordingly", "overall", "notably", "indeed", "meanwhile"]

HEDGES = ["may", "might", "could", "suggest", "suggests", "suggesting",
          "appears", "appear", "likely", "unlikely", "possible", "possibly",
          "potentially", "seem", "seems", "perhaps", "probably", "approximately",
          "tend", "tends", "presumably"]

BOOSTERS = ["clearly", "markedly", "strongly", "significantly", "substantially",
            "demonstrate", "demonstrates", "demonstrated", "confirm", "confirms",
            "confirmed", "establish", "establishes", "prove", "proves", "show",
            "shows", "showed", "robust", "striking", "dramatic"]

PASSIVE = re.compile(
    r"\b(?:is|are|was|were|be|been|being)\s+(?:\w+ed|shown|found|made|used|"
    r"known|given|taken|seen|done|built|held|left|kept|set)\b", re.IGNORECASE)


def metric(text: str) -> dict:
    raw = strip_references(text)
    # Markdown 结构不能进句长统计：表格行没有句号，会被整块当成一句，
    # 标题与引用块同理。语料是纯文本，这一步对它是空操作。
    raw = "\n".join(l for l in raw.split("\n")
                    if not l.strip().startswith(("|", "#", ">")))

    # 段落必须在压空白之前切 —— 一旦 clean() 把 \n\n 压成空格，段结构就没了
    paras = [p for p in re.split(r"\n\s*\n", raw) if len(p.strip()) > 120]
    if len(paras) < 5:                     # PDF 提取文本常无空行，退回整体
        paras = []
    para_sents = [len(split_sents(clean(p))) for p in paras]
    para_sents = [x for x in para_sents if x > 0]

    body = clean(raw)
    sents = split_sents(body)
    words = re.findall(r"[A-Za-z][A-Za-z'\-]*", body)
    n_w = max(len(words), 1)
    lens = [len(re.findall(r"[A-Za-z][A-Za-z'\-]*", s)) for s in sents]
    lens = [x for x in lens if x > 0]

    q1, med, q3 = (st.quantiles(lens, n=4)[0], st.median(lens),
                   st.quantiles(lens, n=4)[2]) if len(lens) > 3 else (0, 0, 0)

    starts = Counter()
    for s in sents:
        low = s.lower()
        for c in CONNECTIVES:
            if low.startswith(c + " ") or low.startswith(c + ","):
                starts[c] += 1
                break
        else:
            starts["<none>"] += 1

    grams = Counter()
    toks = [w.lower() for w in words]
    for i in range(len(toks) - 2):
        if len(toks[i]) > 3 and toks[i] not in ("the", "this", "that", "these", "those"):
            grams[" ".join(toks[i:i + 3])] += 1

    per1k = lambda hits: round(1000 * hits / n_w, 2)
    low_body = body.lower()

    return {
        "words": n_w,
        "sentences": len(sents),
        "sent_len_median": round(med, 1),
        "sent_len_q1": round(q1, 1),
        "sent_len_q3": round(q3, 1),
        "sent_len_mean": round(st.mean(lens), 1) if lens else 0,
        "sent_gt35_pct": round(100 * sum(1 for x in lens if x > 35) / max(len(lens), 1), 1),
        "sent_lt12_pct": round(100 * sum(1 for x in lens if x < 12) / max(len(lens), 1), 1),
        "connective_rate_pct": round(100 * sum(v for k, v in starts.items()
                                               if k != "<none>") / max(len(sents), 1), 1),
        "connective_top": dict(Counter({k: v for k, v in starts.items()
                                        if k != "<none>"}).most_common(6)),
        "passive_per_1k": per1k(len(PASSIVE.findall(body))),
        "hedge_per_1k": per1k(sum(len(re.findall(r"\b" + re.escape(h) + r"\b", low_body))
                                  for h in HEDGES)),
        "booster_per_1k": per1k(sum(len(re.findall(r"\b" + re.escape(b) + r"\b", low_body))
                                    for b in BOOSTERS)),
        "para_mean_sents": round(st.mean(para_sents), 1) if para_sents else 0,
        "trigram_top": dict(grams.most_common(12)),
    }


# ---------------------------------------------------------------- 报告
KEYS = [
    ("sent_len_median", "句长中位数（词）", "越高越长句；差 3 词以上值得看"),
    ("sent_len_q3", "句长上四分位", "长句上限"),
    ("sent_gt35_pct", "超过 35 词的句子占比（%）", "长句堆积是 AI 味的常见信号"),
    ("sent_lt12_pct", "短于 12 词的句子占比（%）", "全是长句会显得平；人类写作有短句"),
    ("connective_rate_pct", "句首连接词占比（%）", "占比过高=路标语过密"),
    ("passive_per_1k", "被动语态（每千词）", "方法段高属正常；讨论段高要警惕"),
    ("hedge_per_1k", "模糊限制词（每千词）", "结论句里过少=过度宣称"),
    ("booster_per_1k", "强化词（每千词）", "过多=像宣传稿"),
    ("para_mean_sents", "段均句数", "段落节奏"),
]


def md_report(profile):
    c, d = profile["corpus"], profile["draft"]
    out = ["# 风格备忘（自动生成）", "",
           "> 由 `scripts/style_fingerprint.py` 生成。语料 = 目标刊/同领域已发表论文；",
           "> 草稿 = 本项目正文。**delta 是提示不是标准**：样本只有几篇，不能机械对齐，",
           "> 更不该为了凑数字把一句话改写得更差。", "",
           "## 语料来源", ""]
    for f, n in profile["corpus_files"]:
        out.append(f"- `{os.path.basename(f)}`（{n:,} 词）")
    out += ["", "## 六组指标", "",
            "| 指标 | 语料 | 草稿 | 差 | 解读 |", "|---|---|---|---|---|"]
    for k, label, note in KEYS:
        a, b = c.get(k, 0), d.get(k, 0)
        diff = round(b - a, 1)
        flag = "" if abs(diff) <= (0.15 * a if a else 1) else " **≠**"
        out.append(f"| {label} | {a} | {b} | {diff:+}{flag} | {note} |")

    out += ["", "## 句首连接词", "",
            f"**语料**：{', '.join(f'{k} {v}' for k, v in c['connective_top'].items()) or '无'}",
            "",
            f"**草稿**：{', '.join(f'{k} {v}' for k, v in d['connective_top'].items()) or '无'}",
            "", "## 高频三词组（前 8）", "",
            f"**语料**：{'; '.join(list(c['trigram_top'])[:8]) or '无'}",
            "",
            f"**草稿**：{'; '.join(list(d['trigram_top'])[:8]) or '无'}",
            "", "## 怎么用", "",
            "1. 只改标了 **≠** 的项，且只改到「这一句读起来不像模板」为止。",
            "2. 数字、引用编号、结论方向一个字不动。",
            "3. 改完重跑本脚本，delta 应收窄；若反而变大，回退。",
            "4. 语料里 `significantly` 之类的强化词密度若接近 0，正文的对应词要逐个审。",
            ""]
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", action="append", required=True,
                    help="语料文件，可多次传入")
    ap.add_argument("--draft", required=True, help="待检稿件（.md）")
    ap.add_argument("--out-dir", default="results")
    args = ap.parse_args()

    corpus_text, corpus_files = [], []
    for f in args.corpus:
        t = open(f, encoding="utf-8", errors="replace").read()
        corpus_text.append(t)
        corpus_files.append((f, len(t.split())))
    c = metric("\n\n".join(corpus_text))

    draft_text = open(args.draft, encoding="utf-8", errors="replace").read()
    d = metric(draft_text)

    delta = {k: round(d.get(k, 0) - c.get(k, 0), 2) for k, _, _ in KEYS}

    profile = {"corpus_files": corpus_files, "corpus": c, "draft": d,
               "delta": delta, "draft_file": args.draft}
    os.makedirs(args.out_dir, exist_ok=True)
    with open(os.path.join(args.out_dir, "style_profile.json"), "w",
              encoding="utf-8") as fh:
        json.dump(profile, fh, ensure_ascii=False, indent=2)
    with open(os.path.join(args.out_dir, "风格备忘.md"), "w", encoding="utf-8") as fh:
        fh.write(md_report(profile))

    print(f"[corpus] {c['words']:,} words / {c['sentences']} sentences "
          f"from {len(corpus_files)} files")
    print(f"[draft ] {d['words']:,} words / {d['sentences']} sentences")
    for k, label, _ in KEYS:
        print(f"  {label:28s} corpus {c.get(k):>7}   draft {d.get(k):>7}   "
              f"delta {delta[k]:+}")
    print(f"\nwritten: {args.out_dir}/style_profile.json, {args.out_dir}/风格备忘.md")


if __name__ == "__main__":
    main()
