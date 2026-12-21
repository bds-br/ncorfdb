import pandas as pd
import csv
import argparse
import ast  # mais seguro que eval()
import os

# Argumentos da linha de comando
parser = argparse.ArgumentParser(description="Corrige CSV e adiciona cabe�alho.")
parser.add_argument("-i", "--input", required=True, help="Caminho para o arquivo CSV de entrada.")
parser.add_argument(
    "-e", "--experiment_name",
    required=True,
    help="O nome do experimento a ser processado (ex: 'combined_tools_v1')."
)
args = parser.parse_args()

# Nome do arquivo atual
name_file = os.path.basename(__file__)  # ex: run_algumacoisa.py
# Remove "run_" do início e ".py" do final
name_tool = name_file.replace("run_", "").replace("_transfer_metadata.py", "")

arquivo_entrada = os.path.join(args.input)
arquivo_saida = os.path.join('..','..','metadata',args.experiment_name, f'{args.experiment_name}_{name_tool}.txt')


# Read the file with pandas

try:
    df = pd.read_csv(arquivo_entrada)
except FileNotFoundError:
    print(f"Erro: O arquivo {arquivo_entrada} não foi encontrado.")
    exit()

# Cria o novo DataFrame
transfer_df = pd.DataFrame()

# Mapeia as colunas
transfer_df['orf_name'] = df['orf_id']
transfer_df['nt_orf_sequence'] = None 
transfer_df['result'] = df['classification'].apply(lambda x: 'Coding' if 'sam' in str(x) else 'Non-coding')
transfer_df['value'] = df['probability']

# Salva o novo DataFrame no arquivo de saída
transfer_df.to_csv(arquivo_saida, index=False)
print(f"Processamento concluído. Arquivo salvo em: {arquivo_saida}")
