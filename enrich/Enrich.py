#!/usr/bin/env python3

import pandas as pd
from scipy.stats import hypergeom, fisher_exact
import numpy as np

class EnrichmentAnalyzer:
    def __init__(self, go_anno_data, de_genes):
        self.go_anno_data = go_anno_data
        self.de_genes = set(de_genes)  # Use set for faster lookups
        self.total_genes_num = len(go_anno_data['Geneid'].unique())
        self.de_genes_num = len(de_genes)

    def hypergeometric_test(self, de_count, bg_count):
        return hypergeom.sf(de_count - 1, self.total_genes_num, bg_count, self.de_genes_num)

    def fisher_test(self, de_count, bg_count):
        table = [
            [de_count, self.de_genes_num - de_count],  # DE genes in GO and not in GO
            [bg_count - de_count, self.total_genes_num - bg_count]  # BG genes in GO and not in GO
        ]
        _, p_value = fisher_exact(table, 'greater')  # Use 'greater' to mimic right-tail test
        return p_value

    def calculate_p_values(self, method='hypergeometric'):
        results = []
        for go_id, group in self.go_anno_data.groupby('GO_ID'):
            de_count = sum(group['Geneid'].isin(self.de_genes))
            bg_count = len(group)
            if de_count > 0:
                if method == 'hypergeometric':
                    p_value = self.hypergeometric_test(de_count, bg_count)
                elif method == 'fisher':
                    p_value = self.fisher_test(de_count, bg_count)
                results.append((go_id, de_count, bg_count, p_value))
        return pd.DataFrame(results, columns=['GO_ID', 'DE_count', 'Bg_count', 'P_value'])






de_results = '/share/work/wanghj/project_scr/enrich/test_Enrich/gene.xls'
go_anno = '/share/work/wanghj/project_scr/enrich/test_Enrich/enrichment/go_anno.txt'



de_results_data = pd.read_csv(de_results,  header=0, names=['Geneid'])
go_anno_data = pd.read_csv(go_anno, sep='\t', header=None, names=['Geneid', 'GO_ID'])


analyzer = EnrichmentAnalyzer(go_anno_data, de_genes)
results_hyper = analyzer.calculate_p_values(method='hypergeometric')
results_fisher = analyzer.calculate_p_values(method='fisher')


print("Results using Hypergeometric Test:\n", results_hyper)
print("Results using Fisher's Exact Test:\n", results_fisher)





# preview
de_results_data.head()
go_anno_data.head()

total_genes_num = len(go_anno_data['Geneid'].unique())

de_genes = de_results_data['Geneid']
de_genes_num = len(de_genes)


results = []
for go_id, group in go_anno_data.groupby('GO_ID'):
    de_count = group['Geneid'].isin(de_genes).sum()
    bg_count = len(group)
    if de_count > 0:
        p_value = hypergeom.sf(de_count - 1, total_genes_num, bg_count, de_genes_num)
        results.append((go_id, de_count, bg_count, p_value))

# 将结果转换为 DataFrame
results_df = pd.DataFrame(results, columns=['GO_ID', 'DE_count', 'Bg_count', 'P_value'])
results_df['Corrected_P_value'] = multipletests(results_df['P_value'], method='fdr_bh')[1]



go_name = pd.read_csv('/share/work/wanghj/project_scr/enrich/Enrich/go.txt', sep='\t', header = None, names = ['GO_ID', 'description', 'GO_class', 'detailed'])
merged = pd.merge(results_df, go_name[['GO_ID', 'GO_class', 'description']], on='GO_ID', how='inner')




# class GOEnrichmentCalculator:
#     def __init__(self, de_results, go_anno, pvalue, qvalue):
#         self.go_name = '/share/work/wanghj/project_scr/enrich/Enrich/go.txt'
#         self.de_results = pd.read_csv(de_results)
#         self.go_anno = pd.read_csv(go_anno)
#         self.pvalue = pvalue
#         self.qvalue = qvalue


#     def calculate_pvalues(self):
#         # 使用.iloc来指定列的位置
#         total_genes = len(self.go_anno.iloc[:, 1].unique())
#         de_genes = self.de_results.iloc[:, 0].unique()
#         total_de = len(de_genes)

#         # 遍历每个GO term，计算P值
#         p_values = []
#         for go_id, group in self.go_anno.groupby(self.go_anno.iloc[:, 1]):
#             de_count = len(set(group.iloc[:, 0]).intersection(de_genes))
#             bg_count = len(group.iloc[:, 0])
#             if de_count > 0:
#                 p = hypergeom.sf(de_count - 1, total_genes, bg_count, total_de)












def main():
    script = os.path.dirname(os.path.realpath(__file__))
    script_path = os.path.join(script, "Enrich/")


    # if args.command == 'all' or args.command == 'kegg':

    #     kegg_cmd = f"Rscript {script_path}kegg_enrich.r -deG {args.input} -id {args.ref} -od {args.output} -key {args.key}"

    #     print (kegg_cmd)
    #     # subprocess.run(kegg_cmd)

    if args.command == 'all' or args.command == 'go':


        def check_two_columns_fast(file_path, delimiter='\t'):
            with open(file_path, 'r') as file:
                for line in file:
                    # Strip removes leading/trailing whitespace, split splits the line by delimiter
                    parts = line.strip().split(delimiter)
                    if len(parts) != 2:
                        return False
            return True
        


        if check_two_columns_fast(args.GOid):
            go_anno = args.GOid
        else:
            subprocess.run([f"{script_path}go_long_type", args.GOid, f"{args.output}/go_anno.txt"])
            go_anno = f"{args.output}/go_anno.txt"

        go_results = GOEnrichmentCalculator(args.de_results, go_anno, args.Pvalue, args.Qvalue)
        pd.read_csv(go_results.calculate_pvalues()).to_csv(f"{args.output}/go_enrichment.txt", sep='\t', index=False)
        
        # go_cmd = f"Rscript {script_path}go_enrich.r -d {args.de_results} -g {go_anno} -od {args.output} -key {args.key}"
        # print (go_cmd)
        # subprocess.run(go_cmd)




if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run enrichment analysis for GO and KEGG pathways.")
    parser.add_argument("--command", type=str, choices=['all', 'kegg', 'go'], default='all', help="Command to specify the type of analysis: all, kegg, go")
    parser.add_argument("-d", "--de_results", type=str, required=True, help="Differential expression results file")
    parser.add_argument("-o", "--output", type=str, default= os.path.join(os.getcwd(), 'enrichment'), help="Output directory"),
    
    parser.add_argument("-G", "--GOid", type=str, help="GO ID file")
    parser.add_argument("-K", "--KOid", type=str, help="KEGG ID file")
    parser.add_argument("-k", "--key", type=str, default='demo', help="Differential group identifier")
    parser.add_argument("-p", "--Pvalue", type=float, default=0.05, help="P-value cutoff for enrichment")
    parser.add_argument("-q", "--Qvalue", type=float, default=0.1, help="Q-value cutoff for enrichment")

    args = parser.parse_args()

    if not os.path.exists(args.output):
        os.makedirs(args.output)

    main()

