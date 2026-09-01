import pandas as pd
import re


# ============================================================
# 输入文件
# ============================================================

# 表1：
# loc    fl_CN    ns_CN
cn_file = "lifton_fl_ns_CN.tsv"

# 表2：
# xp    loc
xp_loc_file = "LOC_annotation.tsv"

# NACHT 区间文件：
# GCF_932526225.1_XP_032226292.2    335    579
nacht_file = "Nematostella_nacht_unique.bed"


# ============================================================
# 输出文件
# ============================================================

# iTOL external shape 文件
itol_output = "itol_fl_ns_CN_external_shapes.txt"

# 可选：输出中间合并结果，方便检查
merged_output = "nacht_xp_CN_summary.tsv"


# ============================================================
# 1. 读取 CN 表
#
# 格式：
# loc    fl_CN    ns_CN
# ============================================================

cn_df = pd.read_csv(
    cn_file,
    sep="\t",
    dtype={"loc": str}
)

# 去除列名可能存在的前后空格
cn_df.columns = cn_df.columns.str.strip()

print("CN table columns:")
print(cn_df.columns.tolist())


# ============================================================
# 2. 读取 XP -> LOC 表
#
# 格式：
# xp    loc
# ============================================================

xp_loc_df = pd.read_csv(
    xp_loc_file,
    sep="\t",
    dtype=str
)

xp_loc_df.columns = xp_loc_df.columns.str.strip()

print("\nXP-LOC table columns:")
print(xp_loc_df.columns.tolist())


# ============================================================
# 3. 根据：
#
# xp_loc.loc == cn.loc
#
# 找到每个 XP 对应的 fl_CN / ns_CN
#
# 最终得到：
# xp    loc    fl_CN    ns_CN
# ============================================================

xp_cn_df = xp_loc_df.merge(
    cn_df[["loc", "fl_CN", "ns_CN"]],
    on="loc",
    how="left"
)


# ============================================================
# 4. 检查哪些 XP 通过 LOC 没找到 CN
# ============================================================

missing_loc = xp_cn_df[
    xp_cn_df["fl_CN"].isna()
    & xp_cn_df["ns_CN"].isna()
]

if len(missing_loc) > 0:
    print(
        f"\nWARNING: 有 {len(missing_loc)} 个 XP "
        "通过 LOC 没找到 fl_CN / ns_CN："
    )

    print(
        missing_loc[
            ["xp", "loc"]
        ].to_string(index=False)
    )
else:
    print("\n所有 XP 都成功通过 LOC 找到了 CN。")


# ============================================================
# 5. 读取 NACHT 区间文件
#
# 无 header，例如：
#
# GCF_932526225.1_XP_032226292.2    335    579
#
# BED 的 start 是 0-based
# 树节点使用 1-based start，因此后面 start + 1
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
# 6. 从 NACHT 文件第一列提取 XP accession
#
# 例如：
#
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


# 检查未提取到 XP 的记录
no_xp = nacht_df[nacht_df["xp"].isna()]

if len(no_xp) > 0:
    print(
        f"\nWARNING: 有 {len(no_xp)} 条 NACHT 记录 "
        "无法从第一列提取 XP ID："
    )
    print(no_xp["raw_id"].to_string(index=False))


# ============================================================
# 7. 构造树 leaf ID
#
# 输入：
#
# GCF_932526225.1_XP_032226292.2    335    579
#
# 树：
#
# GCF_932526225.1_XP_032226292.2_336-579
# ============================================================

nacht_df["tree_id"] = (
    nacht_df["raw_id"]
    + "_"
    + (nacht_df["start"] + 1).astype("Int64").astype(str)
    + "-"
    + nacht_df["end"].astype("Int64").astype(str)
)


# ============================================================
# 8. 根据 XP 合并 CN
#
# NACHT record
#     ↓
# XP
#     ↓
# XP -> LOC -> fl_CN / ns_CN
# ============================================================

merged = nacht_df.merge(
    xp_cn_df[
        [
            "xp",
            "loc",
            "fl_CN",
            "ns_CN"
        ]
    ],
    on="xp",
    how="left"
)


# ============================================================
# 9. CN 转为数字
# ============================================================

merged["fl_CN"] = pd.to_numeric(
    merged["fl_CN"],
    errors="coerce"
)

merged["ns_CN"] = pd.to_numeric(
    merged["ns_CN"],
    errors="coerce"
)


# ============================================================
# 10. 检查 NACHT 中哪些 XP 没匹配到 CN
# ============================================================

missing_xp = merged[
    merged["fl_CN"].isna()
    & merged["ns_CN"].isna()
]

if len(missing_xp) > 0:
    print(
        f"\nWARNING: NACHT 文件中有 "
        f"{len(missing_xp)} 条记录没有找到 CN："
    )

    print(
        missing_xp[
            [
                "raw_id",
                "xp",
                "tree_id"
            ]
        ].to_string(index=False)
    )
else:
    print(
        "\nNACHT 文件中的所有 XP "
        "都成功匹配到了 CN。"
    )


# ============================================================
# 11. 输出 summary，方便检查
# ============================================================

merged[
    [
        "tree_id",
        "raw_id",
        "xp",
        "loc",
        "start",
        "end",
        "fl_CN",
        "ns_CN"
    ]
].to_csv(
    merged_output,
    sep="\t",
    index=False
)

print(
    f"\n已输出检查文件：{merged_output}"
)


# ============================================================
# 12. 写 iTOL DATASET_EXTERNALSHAPE
#
# 两个 field：
#   fl_CN
#   ns_CN
#
# CN 数值本身控制 shape size。
#
# 第一列必须与树的 leaf ID 完全一致。
#
# 缺失值写成 0，这样该位置不显示有效大小的点。
# ============================================================

with open(itol_output, "w") as f:

    f.write("DATASET_EXTERNALSHAPE\n")
    f.write("SEPARATOR TAB\n")

    f.write("DATASET_LABEL\tCopy number\n")
    f.write("COLOR\t#000000\n")

    # 两个外圈 field 的颜色
    f.write("FIELD_COLORS\t#E76F51\t#457B9D\n")

    # 两个 field 的标签
    f.write("FIELD_LABELS\tfl_CN\tns_CN\n")

    # 外圈显示设置
    f.write("DASHED_LINES\t0\n")
    f.write("SHAPE_TYPE\t2\n")
    f.write("COLOR_FILL\t1\n")
    f.write("SHOW_VALUES\t0\n")
    f.write("SHOW_LABELS\t1\n")
    f.write("SHAPE_SPACING\t5\n")

    f.write("\nDATA\n")

    for _, row in merged.iterrows():

        tree_id = row["tree_id"]

        fl_cn = row["fl_CN"]
        ns_cn = row["ns_CN"]

        # 缺失 CN 设为 0
        if pd.isna(fl_cn):
            fl_cn = 0

        if pd.isna(ns_cn):
            ns_cn = 0

        # 如果是整数，则避免输出成 3.0
        if float(fl_cn).is_integer():
            fl_cn = int(fl_cn)

        if float(ns_cn).is_integer():
            ns_cn = int(ns_cn)

        f.write(
            f"{tree_id}\t"
            f"{fl_cn}\t"
            f"{ns_cn}\n"
        )


# ============================================================
# 完成
# ============================================================

print("\n完成。")
print(f"iTOL external shape 文件：{itol_output}")
print(f"检查文件：{merged_output}")
