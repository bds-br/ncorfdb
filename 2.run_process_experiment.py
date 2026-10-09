# -*- coding: utf-8 -*-
import argparse
import json
import os
import pandas as pd
import glob
from typing import Optional


def process_experiment_results(experiment_name: str):
    """
    Processes the results of an experiment.

    Reads a main data file and enriches it with the results from various tools,
    adding a new column for each one.

    Args:
        experiment_name (str): The name of the experiment to be processed.
    Returns:
        tuple[Optional[pd.DataFrame], list[str]]: A tuple containing the combined DataFrame
                                                  and a list with the names of the added columns.
    """


    # 2. Load the main DataFrame
    main_df_path = os.path.join('metadata', f'{experiment_name}.txt')
    try:
        # Try to read the file as a comma-separated CSV
        main_df = pd.read_csv(main_df_path, sep=',',dtype=str)

        if 'orf_name' not in main_df.columns:
            print(f"Error: The 'orf_name' column was not found in the main DataFrame: {main_df_path}")
            return None, []
        print(f"Main DataFrame successfully loaded from: {main_df_path}")
        print(f"Shape of the main DataFrame: {main_df.shape}")

    except FileNotFoundError:
        print(f"Error: Main DataFrame file not found at {main_df_path}")
        return None, []

    # 3. Find and process all tool result files
    results_dir = os.path.join('metadata', experiment_name)
    tool_files_pattern = os.path.join(results_dir, '*.txt')
    tool_files = glob.glob(tool_files_pattern)

    if not tool_files:
        print(f"Warning: No result files found in {results_dir} with the pattern '*.txt'")
    else:
        print(f"\nFound {len(tool_files)} result files to process.")

    added_tool_columns = []

    # 4. Iterate over each file, extract data, and merge into the main DataFrame
    for tool_file_path in tool_files:
        filename = os.path.basename(tool_file_path)

        # Extract the tool name from the filename
        prefix = f"{experiment_name}_"
        suffix = ".txt"
        if filename.startswith(prefix) and filename.endswith(suffix):
            tool_name = filename[len(prefix):-len(suffix)]
        else:
            print(f"Warning: Skipping file with unexpected format: {filename}")
            continue

        print(f"  - Processing tool: {tool_name}")

        try:
            # Read the tool's DataFrame
            tool_df = pd.read_csv(tool_file_path, sep=',', dtype=str)


            if 'orf_name' not in tool_df.columns or 'result' not in tool_df.columns:
                print(f"    Warning: Skipping '{tool_name}' because the 'orf_name' or 'result' column is missing.")
                continue
            duplicados = tool_df[tool_df.duplicated(subset=['orf_name'], keep=False)]
            print(duplicados[['orf_name', 'result']])

            # Create a map from orf_name to the 'result' value
            id_to_result_map = tool_df.set_index('orf_name')['result']

            # Add the new column to the main DataFrame using the map
            main_df[tool_name] = main_df['orf_name'].map(id_to_result_map)
            print(f"    -> Column '{tool_name}' added successfully.")
            added_tool_columns.append(tool_name)

        except Exception as e:
            print(f"    Error processing file {filename}: {e}")

    return main_df, added_tool_columns


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Combines the prediction results of tools into a main data file.",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument(
        '-i', '--input',
        required=True,
        help='Path to the JSON experiment configuration file.\nExample: experiment_combined_tools_v1.json'
    )
    args = parser.parse_args()

        # 1. Read the JSON and get the experiment name
    json_path=args.input
    try:
        with open(json_path, 'r', encoding='utf-8') as f:
            config = json.load(f)
        experiment_name = config['experiment_name']
        print(f"Processing experiment: {experiment_name}")
    except FileNotFoundError:
        print(f"Error: JSON file not found at {json_path}")
    except (json.JSONDecodeError, KeyError) as e:
        print(f"Error reading or parsing the JSON file: {e}")
    
    final_df, added_columns = process_experiment_results(experiment_name)

    if final_df is not None:
        print("\nProcessing complete.")
        print("Final DataFrame information:")
        final_df.info(verbose=False)
        print("\nHead of the final DataFrame:")
        print(final_df.head())

        # Save the final DataFrame
        if experiment_name:
            output_dir = os.path.join('result', experiment_name)
            os.makedirs(output_dir, exist_ok=True)
            output_path = os.path.join(output_dir, f'{experiment_name}.txt')

            final_df.to_csv(output_path, index=False, sep=',')
            print(f"\nFinal DataFrame successfully saved to: {output_path}")

            # Save JSON with the list of added columns
            if added_columns:
                json_output_path = os.path.join(output_dir, f'{experiment_name}.json')
                with open(json_output_path, 'w', encoding='utf-8') as f:
                    json.dump({"tools_columns": added_columns}, f, indent=4)
                print(f"List of added columns saved to: {json_output_path}")
