from fastapi import FastAPI, Query
from fastapi.responses import HTMLResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from pathlib import Path
import pandas as pd
from fastapi.responses import FileResponse
from collections import Counter
from functions.graphics_upset import generate_upset_plot
app = FastAPI(debug=True)

# Configuracoes
CSV_FOLDER = Path("../metadata")

app = FastAPI(title="CSV Explorer")

# Servir arquivos estaticos (se tiver HTML/CSS)
app.mount("/static", StaticFiles(directory="static"), name="static")


@app.get("/", response_class=HTMLResponse)
def index():
    return FileResponse("templates/index.html")

@app.get("/list", response_class=JSONResponse)
def explorer():
    """API simples para retornar a lista de arquivos CSV."""
    files = [f.name for f in CSV_FOLDER.glob("*.txt")]
    return {"files": files}


@app.get("/file")
def view_file(name: str, columns: str = None, nrows: int = 5, split_by: str = None):
    print(columns)
    file_path = CSV_FOLDER / name
    if not file_path.exists():
        return JSONResponse({"error": "Arquivo não encontrado"}, status_code=404)

    if columns:
        columns = columns.split(",")
    else:
        columns = None

    # Se houver split_by, adiciona a coluna ao conjunto (se não estiver)
    if split_by and (columns is not None) and (split_by not in columns):
        columns.append(split_by)

    # Lê o arquivo completo com as colunas selecionadas
    df = pd.read_csv(file_path, usecols=columns, dtype=str)

    if split_by:
        # Seleciona as primeiras nrows para cada categoria
        sampled_df = df.groupby(split_by, group_keys=False).sample(nrows)
    else:
        sampled_df = df.sample(n=nrows)

    print('Fim do /file')

    # Substitui NaN por None para JSON válido
    sampled_df = sampled_df.where(pd.notnull(sampled_df), None)

    return JSONResponse(content=sampled_df.to_dict(orient="records"))


from typing import Optional


@app.get("/search")
def search_in_csv(
    name: str,
    column: str,
    query: str = "",
    limit: int = 10,
    columns: Optional[str] = None
):
    file_path = CSV_FOLDER / name

    if not file_path.exists():
        return JSONResponse(
            {"error": "Arquivo não encontrado"},
            status_code=404
        )

    # Colunas que serão retornadas
    if columns:
        columns = [col.strip() for col in columns.split(",") if col.strip()]
    else:
        columns = None

    results = []

    try:
        for chunk in pd.read_csv(
            file_path,
            chunksize=50000,
            dtype=str,
            low_memory=False
        ):
            # Verifica se a coluna de busca existe
            if column not in chunk.columns:
                return JSONResponse(
                    {
                        "error": f"Coluna '{column}' não encontrada",
                        "columns": chunk.columns.tolist()
                    },
                    status_code=400
                )

            # Coluna da busca
            serie = chunk[column].fillna("")

            # ==========================================
            # QUERY VAZIA = PROCURAR CAMPOS EM BRANCO
            # ==========================================
            if query == "":
                filtered = chunk[
                    serie.str.strip().eq("")
                ]

            # ==========================================
            # QUERY NORMAL
            # ==========================================
            else:
                filtered = chunk[
                    serie.str.contains(
                        query,
                        case=False,
                        na=False,
                        regex=False
                    )
                ]

            if not filtered.empty:

                # Valida as colunas solicitadas
                if columns:
                    missing = [
                        col for col in columns
                        if col not in chunk.columns
                    ]

                    if missing:
                        return JSONResponse(
                            {
                                "error": "Coluna(s) não encontrada(s)",
                                "missing": missing,
                                "columns": chunk.columns.tolist()
                            },
                            status_code=400
                        )

                    filtered = filtered[columns]

                filtered = filtered.fillna("").astype(str)

                results.extend(
                    filtered.to_dict(orient="records")
                )

            # Já encontrou a quantidade solicitada
            if len(results) >= limit:
                break

    except pd.errors.EmptyDataError:
        return JSONResponse(
            {"error": "O arquivo CSV está vazio"},
            status_code=400
        )

    except pd.errors.ParserError as e:
        return JSONResponse(
            {
                "error": "Erro ao ler o CSV",
                "details": str(e)
            },
            status_code=400
        )

    except Exception as e:
        return JSONResponse(
            {
                "error": "Erro interno",
                "details": str(e),
                "type": type(e).__name__
            },
            status_code=500
        )

    return results[:limit]




@app.get("/unique")
def unique_values(name: str, column: str, column_sub: str):
    file_path = CSV_FOLDER / name

    if not file_path.exists():
        return JSONResponse(
            {"error": "Arquivo não encontrado"},
            status_code=404
        )

    counts = Counter()

    for chunk in pd.read_csv(
        file_path,
        usecols=[column, column_sub],
        chunksize=100000,
        dtype=str,
        keep_default_na=False
    ):

        # Divide pelos ';' e transforma cada valor em uma linha
        exploded = (
            chunk.assign(
                **{
                    column_sub: chunk[column_sub]
                    .str.split(";")
                }
            )
            .explode(column_sub)
        )

        # Remove espaços extras
        exploded[column] = exploded[column].str.strip()
        exploded[column_sub] = exploded[column_sub].str.strip()

        # Remove valores vazios
        exploded = exploded[
            exploded[column_sub].ne("")
        ]

        # Conta os pares diretamente
        counts.update(
            zip(
                exploded[column],
                exploded[column_sub]
            )
        )

    # JSON-friendly
    result = [
        {
            "coluna": val[0],
            "subcoluna": val[1],
            "quantidade": qtd
        }
        for val, qtd in counts.items()
    ]

    print(counts.items())

    return result




    
@app.get("/uniquenosplit")
def uniquenosplit_values(name: str, column: str, column_sub: str):
    file_path = CSV_FOLDER / name
    if not file_path.exists():
        return JSONResponse({"error": "Arquivo não encontrado"}, status_code=404)

    counts = Counter()
    for chunk in pd.read_csv(
        file_path,
        usecols=[column, column_sub],
        chunksize=100000,
        dtype=str
    ):
        pairs = zip(
            chunk[column].fillna("NAN").replace("nan", "NAN"),
            chunk[column_sub].fillna("NAN").replace("nan", "NAN")
        )
        counts.update(pairs)

    # Transforma em JSON-friendly
    result = [
        {
            "coluna": val[0],
            "subcoluna": val[1],
            "quantidade": qtd
        }
        for val, qtd in counts.items()
    ]

    print(counts.items())

    return result

@app.get("/columns", response_class=JSONResponse)
def get_columns(name: str):
    file_path = CSV_FOLDER / name
    if not file_path.exists():
        return JSONResponse({"error": "Arquivo não encontrado"}, status_code=404)
    # Leitura só das colunas (sem dados) para ser rápido
    df = pd.read_csv(file_path, nrows=0,dtype=str)
    return {"columns": df.columns.tolist()}


@app.get("/graphics/upset")
def get_upset_plot(name: str, sequence_col: str, study_col: str):
    file_path = CSV_FOLDER / name
    if not file_path.exists():
        return JSONResponse({"error": "Arquivo não encontrado"}, status_code=404)

    try:
        img_base64 = generate_upset_plot(str(file_path), sequence_col, study_col)
        return {"image": f"data:image/png;base64,{img_base64}"}
    except Exception as e:
        return JSONResponse({"error": str(e)}, status_code=500)
