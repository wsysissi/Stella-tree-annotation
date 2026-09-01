import pandas as pd
import re


# ============================================================
# 输入文件
# ============================================================

deg23_file = "DEG_23_vs_C.csv"
deg33_file = "DEG_33_vs_C.csv"

# XP -> LOC
# 格式：
# xp    loc
xp_loc_file = "../LOC_annotation.tsv"

# NACHT BED:
# GCF_932526225.1_XP_032226292.2    335    579
nacht_file = "../Nematostella_nacht_unique.bed"


# ============================================================
# DEG 筛选标准
# ============================================================

PADJ_CUTOFF = 0.1
LOG2FC_CUTOFF = 0


# ============================================================
# iTOL 星号设置
# ============================================================

STAR_SIZE = 20
EXTERNAL_POSITION = -1


# ============================================================
# 输出文件
# ============================================================

deg23_output = "itol_DEG_23_vs_C_stars.txt"
deg33_output = "itol_DEG_33_vs_C_stars.txt"

summary23_output = "DEG_23_vs_C_tree_mapping.tsv"
summary33_output = "DEG_33_vs_C_tree_mapping.tsv"


# ============================================================
# 1. 读取 XP -> LOC
# ============================================================

xp_loc_df = pd.read_csv(
    xp_loc_file,
    sep="\t",
    dtype=str
)

xp_loc_df.columns = xp_loc_df.columns.str.strip()

if "xp" not in xp_loc_df.columns or "loc" not in xp_loc_df.columns:
    raise ValueError("LOC_annotation.tsv 必须包含列名 xp 和 loc")

xp_loc_df["xp"] = xp_loc_df["xp"].astype(str).str.strip()
xp_loc_df["loc"] = xp_loc_df["loc"].astype(str).str.strip()

print("XP-LOC table columns:")
print(xp_loc_df.columns.tolist())


# ============================================================
# 2. 读取 NACHT BED
# ============================================================

nacht_df = pd.read_csv(
    nacht_file,
    sep="\t",
    header=None,
    usecols=[0, 1, 2],
    names=["raw_id", "start", "end"]
)

nacht_df["raw_id"] = nacht_df["raw_id"].astype(str)

nacht_df["start"] = pd.to_numeric(
    nacht_df["start"],
    errors="coerce"
)

nacht_df["end"] = pd.to_numeric(
    nacht_df["end"],
    errors="coerce"
)


# ============================================================
# 3. 提取 XP
#
# 例如：
# GCF_932526225.1_XP_032226292.2
# ->
# XP_032226292.2
# ============================================================

def extract_xp(seq_id):
    match = re.search(
        r"(XP_\d+\.\d+)",
        str(seq_id)
    )

    if match:
        return match.group(1)

    return None


nacht_df["xp"] = nacht_df["raw_id"].apply(extract_xp)


# ============================================================
# 4. 构造树 leaf ID
#
# BED:
# GCF_932526225.1_XP_032226292.2    335    579
#
# Tree:
# GCF_932526225.1_XP_032226292.2_336-579
#
# start + 1
# ============================================================

nacht_df["tree_id"] = (
    nacht_df["raw_id"]
    + "_"
    + (nacht_df["start"] + 1).astype("Int64").astype(str)
    + "-"
    + nacht_df["end"].astype("Int64").astype(str)
)


# ============================================================
# 5. NACHT XP -> LOC
# ============================================================

nacht_loc_df = nacht_df.merge(
    xp_loc_df[["xp", "loc"]],
    on="xp",
    how="left"
)


# ============================================================
# 6. 读取并筛选 DEG
#
# 筛选标准：
# padj < PADJ_CUTOFF
# 且
# abs(log2FoldChange) >= LOG2FC_CUTOFF
# ============================================================

def read_deg_file(
    filename,
    padj_cutoff=PADJ_CUTOFF,
    log2fc_cutoff=LOG2FC_CUTOFF
):
    deg = pd.read_csv(filename)

    # 第一列是 LOC
    first_col = deg.columns[0]

    deg = deg.rename(
        columns={first_col: "loc"}
    )

    deg["loc"] = (
        deg["loc"]
        .astype(str)
        .str.strip()
    )

    deg["padj"] = pd.to_numeric(
        deg["padj"],
        errors="coerce"
    )

    deg["log2FoldChange"] = pd.to_numeric(
        deg["log2FoldChange"],
        errors="coerce"
    )

    print(
        f"\n{filename}: 原始共有 {len(deg)} 个 LOC"
    )

    deg = deg[
        (deg["padj"] < padj_cutoff)
        &
        (
            deg["log2FoldChange"].abs()
            >= log2fc_cutoff
        )
    ].copy()

    deg = deg.drop_duplicates(
        subset=["loc"]
    )

    print(
        f"{filename}: 筛选后有 {len(deg)} 个 DEG LOC "
        f"(padj < {padj_cutoff}, "
        f"|log2FC| >= {log2fc_cutoff})"
    )

    return deg


deg23_df = read_deg_file(deg23_file)
deg33_df = read_deg_file(deg33_file)


# ============================================================
# 7. DEG LOC -> tree leaf
# ============================================================

def map_deg_to_tree(deg_df, dataset_name):

    mapped = nacht_loc_df.merge(
        deg_df,
        on="loc",
        how="inner"
    )

    # 一个 LOC 可能对应多个 XP；
    # 一个 XP 也可能有多个 NACHT domain。
    # 因此每个 tree_id 都保留。
    mapped = mapped.drop_duplicates(
        subset=["tree_id"]
    )

    print(
        f"{dataset_name}: "
        f"匹配到 {len(mapped)} 个 DEG 树叶节点"
    )

    return mapped


deg23_tree = map_deg_to_tree(
    deg23_df,
    "DEG_23_vs_C"
)

deg33_tree = map_deg_to_tree(
    deg33_df,
    "DEG_33_vs_C"
)


# ============================================================
# 8. 检查未映射 DEG LOC
# ============================================================

def print_unmapped_deg(
    deg_df,
    mapped_df,
    dataset_name
):
    all_locs = set(
        deg_df["loc"].dropna()
    )

    mapped_locs = set(
        mapped_df["loc"].dropna()
    )

    unmapped = sorted(
        all_locs - mapped_locs
    )

    print(
        f"{dataset_name}: "
        f"{len(unmapped)} 个筛选后的 DEG LOC "
        "没有对应到 NACHT 树叶节点"
    )

    if unmapped:
        print("前 20 个未匹配 LOC：")

        for loc in unmapped[:20]:
            print("  ", loc)


print_unmapped_deg(
    deg23_df,
    deg23_tree,
    "DEG_23_vs_C"
)

print_unmapped_deg(
    deg33_df,
    deg33_tree,
    "DEG_33_vs_C"
)


# ============================================================
# 9. 输出检查表
# ============================================================

summary_cols = [
    "tree_id",
    "raw_id",
    "xp",
    "loc",
    "start",
    "end",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
]


def write_summary(
    df,
    filename
):
    cols = [
        c for c in summary_cols
        if c in df.columns
    ]

    df[cols].to_csv(
        filename,
        sep="\t",
        index=False
    )


write_summary(
    deg23_tree,
    summary23_output
)

write_summary(
    deg33_tree,
    summary33_output
)


# ============================================================
# 10. 写 iTOL DATASET_SYMBOL
#
# DATA:
# ID    SYMBOL    SIZE    COLOR    FILL    POSITION
#
# SYMBOL = 3     五角星
# SIZE = STAR_SIZE
# FILL = 1       实心
# POSITION = -1  树外第一圈
#
# 只有满足 DEG 筛选条件的叶节点才写入。
# ============================================================

def write_itol_stars(
    mapped_df,
    output_file,
    dataset_label,
    color,
    star_size=STAR_SIZE,
    external_position=EXTERNAL_POSITION
):
    with open(
        output_file,
        "w"
    ) as f:

        f.write("DATASET_SYMBOL\n")
        f.write("SEPARATOR TAB\n")
        f.write(
            f"DATASET_LABEL\t{dataset_label}\n"
        )
        f.write(
            f"COLOR\t{color}\n"
        )
        f.write("DASHED_LINES\t0\n")

        f.write("\nDATA\n")

        for tree_id in mapped_df["tree_id"]:

            f.write(
                f"{tree_id}\t"
                f"3\t"
                f"{star_size}\t"
                f"{color}\t"
                f"1\t"
                f"{external_position}\n"
            )


# ============================================================
# 11. 生成两个 iTOL 文件
# ============================================================

write_itol_stars(
    deg23_tree,
    deg23_output,
    dataset_label="DEG 23 vs C",
    color="#E76F51"
)

write_itol_stars(
    deg33_tree,
    deg33_output,
    dataset_label="DEG 33 vs C",
    color="#457B9D"
)


# ============================================================
# 完成
# ============================================================

print("\n完成。")
print(
    f"筛选条件：padj < {PADJ_CUTOFF}, "
    f"|log2FC| >= {LOG2FC_CUTOFF}"
)
print(f"五角星大小：{STAR_SIZE}")

print(f"\n23 vs C iTOL 文件：{deg23_output}")
print(f"33 vs C iTOL 文件：{deg33_output}")

print(f"\n23 vs C 检查表：{summary23_output}")
print(f"33 vs C 检查表：{summary33_output}")
