import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import color_logchange


# ============================================================
# 用户参数
# ============================================================

INPUT_FILE = "more_genome_DEG_33_shrink_CN_merged.tsv"
NACHT_FILE = "Nematostella_nacht_unique.bed"

ID_COLUMN = "xp"
VALUE_COLUMN = "log2FoldChange"

ITOL_OUTPUT = "itol_gradient_colors.txt"
COLOR_TABLE_OUTPUT = "gradient_color_mapping.tsv"
COLORBAR_OUTPUT = "gradient_colorbar.png"

COLORBAR_LABEL = VALUE_COLUMN

COLORBAR_WIDTH = 8
COLORBAR_HEIGHT = 1.6
COLORBAR_DPI = 300


# ============================================================
# 1. 读取输入文件
# ============================================================

if INPUT_FILE.lower().endswith(".csv"):
    df = pd.read_csv(INPUT_FILE)
else:
    df = pd.read_csv(INPUT_FILE, sep="\t")

df.columns = df.columns.astype(str).str.strip()

if ID_COLUMN not in df.columns:
    raise ValueError(f"输入文件中找不到 ID 列: {ID_COLUMN}")

if VALUE_COLUMN not in df.columns:
    raise ValueError(f"输入文件中找不到数值列: {VALUE_COLUMN}")

df[ID_COLUMN] = df[ID_COLUMN].astype(str).str.strip()
df[VALUE_COLUMN] = pd.to_numeric(df[VALUE_COLUMN], errors="coerce")

plot_df = df[
    df[VALUE_COLUMN].notna()
    &
    (df[ID_COLUMN] != "")
].copy()

if plot_df.empty:
    raise ValueError("没有可用于上色的有效 ID / 数值")

# ====================
# 1.2 读取nacht.bed文件中的序列号条目 (树中会出现的序列条目)
# ====================
nacht_df = color_logchange.Read_Nacht_Bed(NACHT_FILE)
nacht_df["xp"] = (
    nacht_df["raw_id"]
    .apply(color_logchange.extract_xp)
)
nacht_df=color_logchange.Make_tree_leef_name(nacht_df)

# ====================
# 1.3 从DEG总表中取出nacht.bed文件中的序列号条目 (树中会出现的序列条目)
# ====================
merged = nacht_df.merge(
    plot_df,
    on="xp",
    how="left"
)

# ============================================================
# 2. 原始数值范围
# ============================================================

vmin = merged[VALUE_COLUMN].min()
vmax = merged[VALUE_COLUMN].max()

print("Minimum value:", vmin)
print("Maximum value:", vmax)

if vmin >= 0:
    norm_vmin = -vmax
    norm_vmax = vmax
elif vmax <= 0:
    norm_vmin = vmin
    norm_vmax = abs(vmin)
else:
    norm_vmin = vmin
    norm_vmax = vmax


# ============================================================
# 3. 蓝 -> 白 -> 红
# ============================================================

cmap = LinearSegmentedColormap.from_list(
    "blue_white_red",
    [
        "#3F6FA0",   # negative
        "#FFFFFF",   # zero
        "#D95F5F"    # positive
    ]
)

norm = TwoSlopeNorm(
    vmin=norm_vmin,
    vcenter=0,
    vmax=norm_vmax
)


# ============================================================
# 4. 数值 -> HEX
# ============================================================

def value_to_hex(value):
    rgba = cmap(norm(value))
    return mcolors.to_hex(
        rgba,
        keep_alpha=False
    ).upper()

merged["Color"] = merged[VALUE_COLUMN].apply(value_to_hex)


# ============================================================
# 5. 输出映射表
# ============================================================

merged[
    [
        ID_COLUMN,
        VALUE_COLUMN,
        "Color"
    ]
].to_csv(
    COLOR_TABLE_OUTPUT,
    sep="\t",
    index=False
)


# ============================================================
# 6. 输出 iTOL DATASET_COLORSTRIP
#
# 每个 leaf 一个方框
# 颜色完全由 Python 计算好的 HEX 决定
# ============================================================

with open(
    ITOL_OUTPUT,
    "w",
    encoding="utf-8"
) as f:

    f.write("DATASET_COLORSTRIP\n")
    f.write("SEPARATOR TAB\n")
    f.write("DATASET_LABEL\tZero-centered gradient\n")
    f.write("COLOR\t#000000\n")
    f.write("STRIP_WIDTH\t30\n")
    f.write("BORDER_WIDTH\t0\n")
    f.write("SHOW_LABELS\t0\n")
    f.write("DATA\n")

    for _, row in merged.iterrows():

        tree_id = str(
            row["tree_id"]
        ).strip()

        color = str(
            row["Color"]
        ).strip()

        f.write(
            f"{tree_id}\t"
            f"{color}\n"
        )


# ============================================================
# 7. 生成 vertical colorbar
# ============================================================

fig, ax = plt.subplots(
    figsize=(1.8, 6)
)

ax.set_visible(False)

cax = fig.add_axes(
    [
        0.38,
        0.08,
        0.22,
        0.84
    ]
)

sm = plt.cm.ScalarMappable(
    norm=norm,
    cmap=cmap
)

sm.set_array([])

cbar = fig.colorbar(
    sm,
    cax=cax,
    orientation="vertical"
)

cbar.set_label(
    COLORBAR_LABEL,
    rotation=90,
    labelpad=12
)

if vmin < 0 and vmax > 0:
    ticks = [
        vmin,
        0,
        vmax
    ]

elif vmin >= 0:
    ticks = [
        0,
        vmax
    ]

else:
    ticks = [
        vmin,
        0
    ]

cbar.set_ticks(ticks)

cbar.set_ticklabels(
    [
        f"{x:g}"
        for x in ticks
    ]
)

plt.savefig(
    COLORBAR_OUTPUT,
    dpi=COLORBAR_DPI,
    bbox_inches="tight",
    transparent=False
)

plt.close()

# ============================================================
# 8. 完成
# ============================================================

print()
print("Created:")
print(ITOL_OUTPUT)
print(COLOR_TABLE_OUTPUT)
print(COLORBAR_OUTPUT)

print()
print("Color rule:")
print(f"{vmin:g} -> blue")
print("0 -> white")
print(f"{vmax:g} -> red")

# ============================================================
# 9. 从全刺胞动物 iTOL 注释文件中提取 merged 中对应的 tree_id
# ============================================================

import re
from collections import defaultdict

def extract_merged_entries_from_itol(
    annotation_file,
    merged_df,
    tree_id_column="tree_id"
):
    """
    从全刺胞动物 iTOL DATASET_COLORSTRIP 文件中，
    只保留 merged_df[tree_id] 中存在的条目。

    返回：
        header_lines : DATA 之前的所有 header
        matched_lines: 匹配到的 DATA 行，保存为拆分后的 list
    """

    target_ids = set(
        merged_df[tree_id_column]
        .dropna()
        .astype(str)
        .str.strip()
    )

    header_lines = []
    matched_lines = []

    in_data = False

    with open(
        annotation_file,
        "r",
        encoding="utf-8"
    ) as f:

        for line in f:

            line = line.rstrip("\n")

            if not in_data:

                header_lines.append(line)

                if line.strip() == "DATA":
                    in_data = True

                continue

            # 跳过 DATA 后的空行
            if not line.strip():
                continue

            fields = line.split("\t")

            tree_id = fields[0].strip()

            if tree_id in target_ids:
                matched_lines.append(fields)

    print(
        f"Matched {len(matched_lines)} entries "
        f"from {annotation_file}"
    )

    # 获取实际匹配到的 tree ID
    matched_ids = {
        fields[0].strip()
        for fields in matched_lines
    }

    # 找出没有匹配到的 tree ID
    missing_ids = target_ids - matched_ids

    print(f"Expected entries: {len(target_ids)}")
    print(f"Matched unique entries: {len(matched_ids)}")
    print(f"Missing entries: {len(missing_ids)}")

    if missing_ids:
        print("Missing tree IDs:")

        for tree_id in sorted(missing_ids):
            print(f"    {tree_id}")
    for missing_id in sorted(missing_ids):

        xp = re.search(r"XP_\d+\.\d+", missing_id).group()

        print(f"\nMissing ID: {missing_id}")
        print(f"Searching for XP: {xp}")

        found = False

        with open(annotation_file, "r", encoding="utf-8") as f:

            for line in f:

                tree_id = line.split("\t")[0].strip()

                if xp in tree_id:
                    print(f"    Found in annotation: {tree_id}")
                    found = True

        if not found:
            print("    XP not found in annotation file")
    return header_lines, matched_lines


# ============================================================
# 10. 修改叶节点名称：
#
# Nematostella_vectensis_XP_032238906.2_402-680
# ->
# XP_032238906.2
#
# 如果相同 XP 有多个 NACHT region：
# 较小 region -> XP_xxx_a
# 较大 region -> XP_xxx_b
#
# 排序规则：
# 先比较 region start，
# start 相同时再比较 region end。
# ============================================================

def rename_and_write_nematostella_annotation(
    header_lines,
    matched_lines,
    output_file
):
    """
    将匹配后的 Nematostella tree ID 简化为 XP ID。

    如果同一个 XP 对应两个不同 NACHT region：
        较小 start -> XP_a
        较大 start -> XP_b

    如果以后出现 >2 个相同 XP，也会自动继续：
        _a, _b, _c ...
    """

    pattern = re.compile(
        r"(XP_\d+\.\d+)_([0-9]+)-([0-9]+)$"
    )

    parsed_entries = []

    # --------------------------------------------------------
    # 先解析所有 matched tree ID
    # --------------------------------------------------------

    for fields in matched_lines:

        original_id = fields[0].strip()

        match = pattern.search(original_id)

        if match is None:
            print(
                f"WARNING: cannot parse tree ID: "
                f"{original_id}"
            )
            continue

        xp = match.group(1)

        start = int(
            match.group(2)
        )

        end = int(
            match.group(3)
        )

        parsed_entries.append(
            {
                "xp": xp,
                "start": start,
                "end": end,
                "fields": fields
            }
        )


    # --------------------------------------------------------
    # 按 XP 分组
    # --------------------------------------------------------

    xp_groups = defaultdict(list)

    for entry in parsed_entries:

        xp_groups[
            entry["xp"]
        ].append(
            entry
        )


    # --------------------------------------------------------
    # 给重复 XP 分配 _a / _b
    # --------------------------------------------------------

    rename_map = {}

    for xp, entries in xp_groups.items():

        # 按 NACHT region 从小到大
        entries_sorted = sorted(
            entries,
            key=lambda x: (
                x["start"],
                x["end"]
            )
        )

        # 只有一个 NACHT region
        if len(entries_sorted) == 1:

            entry = entries_sorted[0]

            original_id = (
                entry["fields"][0]
                .strip()
            )

            rename_map[
                original_id
            ] = xp

        # 同一 XP 有多个 NACHT region
        else:

            for i, entry in enumerate(
                entries_sorted
            ):

                suffix = chr(
                    ord("a") + i
                )

                new_id = (
                    f"{xp}_{suffix}"
                )

                original_id = (
                    entry["fields"][0]
                    .strip()
                )

                rename_map[
                    original_id
                ] = new_id

                print(
                    original_id,
                    "->",
                    new_id
                )


    # --------------------------------------------------------
    # 写新的 iTOL 文件
    # --------------------------------------------------------

    with open(
        output_file,
        "w",
        encoding="utf-8"
    ) as f:

        # 原 header 完全保留
        for line in header_lines:
            f.write(
                line + "\n"
            )

        # 写新的 DATA
        for fields in matched_lines:

            original_id = (
                fields[0]
                .strip()
            )

            if original_id not in rename_map:
                continue

            fields_new = (
                fields.copy()
            )

            fields_new[0] = (
                rename_map[
                    original_id
                ]
            )

            f.write(
                "\t".join(
                    fields_new
                )
                + "\n"
            )

    print(
        f"Created: {output_file}"
    )

    return rename_map


# ============================================================
# 11. 使用
# ============================================================
import os
ANNOTATION_FILES = [f for f in os.listdir(
    "itol_top_merged_Nterminal_domain_replaceNA_rings/"
) if f.endswith(".txt") and not f.endswith("_fadded.txt")]

for ANNOTATION_FILE in ANNOTATION_FILES:
    header_lines, matched_lines = (
        extract_merged_entries_from_itol(
            annotation_file=f"itol_top_merged_Nterminal_domain_replaceNA_rings/{ANNOTATION_FILE}",
            merged_df=merged,
            tree_id_column="tree_id"
        )
    )
    NEW_ANNOTATION_FILE=os.path.join(f"{os.path.splitext(ANNOTATION_FILE)[0]}_Nematostella_only.txt")
    rename_map = (
        rename_and_write_nematostella_annotation(
            header_lines=header_lines,
            matched_lines=matched_lines,
            output_file=NEW_ANNOTATION_FILE
        )
    )
