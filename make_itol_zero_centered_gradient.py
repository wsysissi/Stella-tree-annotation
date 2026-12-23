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
    output_file,
    rename_map
):
    """使用统一的命名映射输出注释文件。"""
    with open(output_file, "w", encoding="utf-8") as f:
        for line in header_lines:
            f.write(line + "\n")

        for fields in matched_lines:
            original_id = fields[0].strip()
            if original_id not in rename_map:
                continue
            fields_new = fields.copy()
            fields_new[0] = rename_map[original_id]
            f.write("\t".join(fields_new) + "\n")

    print(f"Created: {output_file}")


# ============================================================
# 11. 使用
# ============================================================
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
    (
        rename_and_write_nematostella_annotation(
            header_lines=header_lines,
            matched_lines=matched_lines,
            output_file=NEW_ANNOTATION_FILE,
            rename_map=rename_map
        )
    )
