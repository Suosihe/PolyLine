import pandas as pd
import numpy as np

# 讀取文件
df = pd.read_csv('hifi_ej2.tsv', sep='\t', header=None, names=['read', 'chromosome', 'position', 'score'])

# 按read和score排序
df_sorted = df.sort_values(by=['read', 'score'], ascending=[True, False])

# 找出每條read的最佳匹配
best_matches = df_sorted.drop_duplicates(subset=['read'], keep='first')

# 刪除有多條同分的reads
duplicate_reads = df_sorted.duplicated(subset=['read'], keep=False)
best_matches = best_matches[~best_matches['read'].isin(df_sorted[duplicate_reads]['read'])]

# 定義一個函數來計算區間
def calculate_bin(position, bin_size=1000000):
    return position // bin_size

# 計算每個reads的區間
best_matches['bin'] = best_matches['position'].apply(calculate_bin)

# 統計每條染色體每1000000bp區間的匹配reads數量
result = best_matches.groupby(['chromosome', 'bin']).size().reset_index(name='count')

# 保存結果到文件
result.to_csv('chromosome_bin_counts.tsv', sep='\t', index=False)

print("處理完成，結果已保存到 chromosome_bin_counts.tsv")
