#! /usr/bin/env python3

import argparse, os
import subprocess

def main(args):
    script = os.path.dirname(os.path.realpath(__file__))
    script_path = os.path.join(script, "enrichment/")
    print(script_path)

    # # 第一步: DEG 注释
    deg_annotation_cmd = f"perl {script_path}DEG_Annotation.pl -DEG {args.input} -id {args.ref} -od {args.output} -key {args.key}"
    print (deg_annotation_cmd)
    subprocess.run(deg_annotation_cmd, shell = True)

    # # 第二步: KEGG 和 GO 富集和映射
    kegg_go_cmd = f"perl {script_path}KeggGo_enrich_map_web.pl -d {args.input} -k {args.key} -i {args.ref} -o {args.output} -map /share/work/database/blastdb/db_file.cfg"
    print (kegg_go_cmd)
    subprocess.run(kegg_go_cmd, shell = True)

    # # # 第三步: KEGG 富集图绘制
    kegg_plot_cmd = f"perl {script_path}kegg_enrichment_plot.pl -enrich_file {args.output}/pathway/kegg_enrichment/{args.key}.KEGG.enrich.stat.xls -od {args.output}/pathway/kegg_enrichment -key {args.key}"
    print (kegg_plot_cmd)
    subprocess.run(kegg_plot_cmd, shell = True)

    # # # 第四步: 绘制 KEGG 直方图
    kegg_hist_cmd = f"perl {script_path}draw_KEGG_histogram.pl --ipf {args.output}/pathway/kegg_enrichment/{args.key}.KEGG.xls --opd {args.output}/pathway/kegg_enrichment/ --prf {args.key}.KEGG"
    print (kegg_hist_cmd)
    subprocess.run(kegg_hist_cmd, shell = True)

    # # 第五步: 绘制 GO DAG 图
    go_dag_cmd = f"perl {script_path}draw_GO_DAG_map.pl -All_GO {args.ref}/*.GO.list.txt -DEG_list {args.input} -od {args.output}/go_enrichment/ -key {args.key}"
    print(go_dag_cmd)
    subprocess.run(go_dag_cmd, shell = True)

    # 第六步: 修改 TopGO
    modify_topgo_cmd = f"perl {script_path}Modify_topgo.pl -indir {args.output}/go_enrichment"
    print(modify_topgo_cmd)
    subprocess.run(modify_topgo_cmd, shell = True)

    # 第七步: 绘制 GO 富集图
    go_enrich_cmd = f"Rscript {script_path}draw_go_enrichment.r {args.output}/go_enrichment/ {args.key}"
    print(go_enrich_cmd)
    subprocess.run(go_enrich_cmd, shell = True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description = "Run DEG and enrichment analysis")
    parser.add_argument("-i", "--input", required = True, help = "Path to DEG file")
    parser.add_argument("-r", "--ref", required = True, help = "Input directory for annotation results")
    parser.add_argument("-o", "--output", default = os.path.join(os.getcwd(), 'Anno_enrichment'), help = "Output directory for enrichment results")
    parser.add_argument("-k", "--key", default = "demo" , help = "Key for the analysis")
    args = parser.parse_args()
    main(args)
