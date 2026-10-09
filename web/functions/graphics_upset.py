import pandas as pd
import matplotlib.pyplot as plt
from upsetplot import plot, from_memberships
import io
import base64
import os

def generate_upset_plot(file_path: str, sequence_col: str, study_col: str) -> str:
    experiment = os.path.splitext(os.path.basename(file_path))[0]
    """
    Gera um gráfico UpSet a partir de um arquivo CSV e retorna como base64.
    """
    df = pd.read_csv(file_path, dtype=str)

    # Filtra dados inválidos e remove duplicatas
    df = df.dropna(subset=[sequence_col, study_col])
    df = df[df[sequence_col].str.strip() != ""]
    print(df[study_col].value_counts())

    # Cria memberships de forma vetorizada
    memberships = df.groupby(sequence_col)[study_col].apply(lambda x: tuple(sorted(x.unique())))
    sequence_counts = pd.Series(1, index=memberships.index)

    upset_data = from_memberships(memberships.tolist(), data=sequence_counts.tolist())
    upset_data = upset_data.groupby(level=upset_data.index.names).sum()

    # Gera o gráfico
    fig = plt.figure(figsize=(12, 8))
    plot(upset_data, show_counts=True)
    plt.suptitle(f"UpSet Plot of Sequence Overlap Between Studies ({sequence_col} vs {study_col})", y=1.02)

    # Garante que a pasta existe
    os.makedirs("result", exist_ok=True)
    
    output_path = os.path.join("result", f"{experiment}upset_plot({sequence_col}X{study_col}).png")
    plt.savefig(output_path, format="png", bbox_inches="tight")

    # Salva no buffer para base64
    buffer = io.BytesIO()
    plt.savefig(buffer, format="png", bbox_inches="tight")
    buffer.seek(0)
    img_base64 = base64.b64encode(buffer.read()).decode("utf-8")
    plt.close(fig)

    return img_base64
