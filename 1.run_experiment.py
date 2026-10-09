import argparse
import json
import subprocess
import sys
import re
import os


# add the path for util.py
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "util")))

from util import Logger

# initialize the logger
logger = Logger("logs/saida.log")
logger.log("Starting execution of 1.run_experiment.py")

def flatten_dict(d, parent_key='', sep='.'):
    items = {}
    for k, v in d.items():
        new_key = f"{parent_key}{sep}{k}" if parent_key else k
        if isinstance(v, dict):
            items.update(flatten_dict(v, new_key, sep=sep))
        else:
            items[new_key] = v
    return items


def substitute_variables(s, variables):
    pattern = r"\{\{(.*?)\}\}"

    def replace(match):
        key = match.group(1).strip()
        return str(variables.get(key, match.group(0)))  # keeps {{key}} if not found

    previous = None
    current = s
    while current != previous:
        previous = current
        current = re.sub(pattern, replace, current)
    return current


def execute_experiment(file_name,config):
    experiment_name = config.get("experiment_name")
    create_dataset = config.get("create_dataset","Yes")
    create_negative_dataset = config.get("create_negative_dataset","Yes")
    create_dataset=create_dataset.lower()

    datasets = config.get("datasets", [])
    tools = config.get("tools", [])
    execs = config.get("execs", [])
    variables_flat_json = flatten_dict(config)

    #Run tools
    logger.log(f"Running the tools")
    #delete all files from rm -f metadata/{{experiment_name}}/

    result=subprocess.run(
        f"rm -rf metadata/{experiment_name}.*",
        shell=True,
        check=True,
        text=True
    )

    result=subprocess.run(
        f"rm -rf metadata/{experiment_name}/*",
        shell=True,
        check=True,
        text=True
    )

    #delete all files from rm -f result/{{experiment_name}}/
    result=subprocess.run(
        f"rm -rf result/{experiment_name}/*",
        shell=True,
        check=True,
        text=True
    )

    #Generate dataset
    #create_dataset informs if the datasets to be concatenated in the metadata will be generated
    # Yes - generates the datasets
    # No - does not generate the datasets (uses previously generated files)
    print("Generating metadata:")
    cmd_template=f"conda run -n ferramentas env PYTHONUNBUFFERED=1 python datasets/run_metadado.py -i {file_name} -c {create_dataset} -n {create_negative_dataset}"    
    cmd = substitute_variables(cmd_template, variables_flat_json)
    print(f'Executing command {cmd}')
    result = subprocess.run(
        cmd,
        shell=True,
        check=True,
        text=True
    )
    print(f"✅ Output:\n{result.stdout}")



    for tool in tools:
        description_tool = tool.get("description", "tool_without_description")
        cmd_template = tool.get("cmd", "")
        cmd_dir = tool.get("directory", "./")
        cmd = substitute_variables(cmd_template, variables_flat_json)

        print(f"⚙️  Tool: {description_tool}")
        print(f"🧪 Command: {cmd}")

        

        logger.log(f"Tool: {description_tool}")
        logger.log(f"Command: {cmd}")
        

        try:
            result = subprocess.run(
                cmd,
                shell=True,
                check=True,
                text=True,
                cwd=cmd_dir,
                stdout=sys.stdout,
                stderr=sys.stderr
            )                
            print(f"✅ Output:\n{result.stdout}")
            if result.stderr:
                print(f"Errors:\n{result.stderr}")
        except subprocess.CalledProcessError as e:
            logger.log(f"ERROR executing {description_tool}:")
            logger.log(f"STDOUT: {e.stdout}")
            logger.log(f"STDERR: {e.stderr}")
            print(f"Failed to execute the command for tool '{description_tool}'")
            print(f"Command: {cmd}")
            print(f"Error: {e.stderr}")


    for exec in execs:
        description_exec = exec.get("description", "exec_without_description")
        cmd_template = exec.get("cmd", "")
        cmd_dir = exec.get("directory", "./")
        cmd = substitute_variables(cmd_template, variables_flat_json)
        print(f"⚙️  Exec: {description_exec}")
        print(f"🧪 Command: {cmd}")

        logger.log(f"Tool: {description_exec}")
        logger.log(f"Command: {cmd}")
        try:
            result = subprocess.run(
                cmd,
                shell=True,
                check=True,
                text=True,
                cwd=cmd_dir,
                stdout=sys.stdout,
                stderr=sys.stderr
            )                
            print(f"✅ Output:\n{result.stdout}")
            if result.stderr:
                print(f"Errors:\n{result.stderr}")
        except subprocess.CalledProcessError as e:
            logger.log(f"ERROR executing {description_exec}:")
            logger.log(f"STDOUT: {e.stdout}")
            logger.log(f"STDERR: {e.stderr}")
            print(f"Failed to execute the command for tool '{description_exec}'")
            print(f"Command: {cmd}")
            print(f"Error: {e.stderr}")

def main():
    parser = argparse.ArgumentParser(description="Executes tools defined in a JSON file on various datasets.")
    parser.add_argument("-i", "--input", required=True, help="Path to the JSON configuration file.")
    args = parser.parse_args()
    
    try:
        with open(args.input, 'r') as f:
            config = json.load(f)
    except Exception as e:
        print(f"Error loading JSON file: {e}")
        return
    logger.log("input: {args.input}")
    execute_experiment(args.input,config)
    logger.log("Finishing execution of 1.run_experiment.py")


if __name__ == "__main__":
    main()
