import pandas as pd
import os

# Diretórios de origem e destino
src_dir = r"c:\Users\robso\OneDrive\Área de Trabalho\Imputacao\Rad"
dest_dir = r"c:\Users\robso\OneDrive\Área de Trabalho\Modelo GLARMA\AjusteGlarmaEAMA11"

files_to_convert = {
    "eama11_imputado_MICE_tendencia.csv": ("MICE - tendência", "EAMA11-tendênciaMICE - Página1.csv"),
    "eama11_imputado_MICE_temporal.csv": ("MICE - temporal", "EAMA11-temporalMICE - Página1.csv"),
    "eama11_imputado_MICE.csv": ("MICE", "EAMA11-MICE - Página1.csv")
}

print("=== Iniciando a conversão dos arquivos MICE ===")

for src_name, (method_label, dest_name) in files_to_convert.items():
    src_path = os.path.join(src_dir, src_name)
    dest_path = os.path.join(dest_dir, dest_name)
    
    if os.path.exists(src_path):
        print(f"Lendo dados de: {src_path}")
        # Carrega o CSV especificando separador ';' e decimal ','
        df = pd.read_csv(src_path, sep=";", decimal=",")
        
        # Cria o arquivo final formatado para o R
        with open(dest_path, "w", encoding="utf-8") as f:
            f.write(f"{method_label}\n")
            f.write("EAMA11\n")
            for val in df["EAMA11"]:
                # Garante representação com vírgula para decimal
                val_str = str(val).replace(".", ",")
                f.write(f'"{val_str}"\n')
        print(f"Arquivo gerado com sucesso: {dest_path}\n")
    else:
        print(f"Aviso: O arquivo {src_path} não foi encontrado!")

print("=== Conversão concluída ===")
