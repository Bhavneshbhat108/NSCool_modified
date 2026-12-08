import os
import subprocess
import shutil
from decimal import Decimal
import pexpect

# Define constants
INPUT_TEMPLATE = "Cool_Y+K"
NSCOOL_EXECUTABLE = "NSCool.out"
MASS_LIST = range(110, 211, 10)  # 110 to 210 in steps of 10

def compile_code():
    os.chdir("Code")
    subprocess.run(["make", "distclean"])
    subprocess.run(["make"])
    os.chdir("..")
    shutil.copy("Code/NSCool.out", "./")

def prepare_input_file(mass, directory, profile_dir):
    input_path = f"Model_1/{INPUT_TEMPLATE}.in"
    temp_input = f"Model_1/Cool_Y+K_{mass}.in"

    # Read template
    with open(input_path, "r") as file:
        lines = file.readlines()

    # Replace lines 5, 17–19
    lines[4]  = f"   'TOV/Profile/{profile_dir}/Prof_{mass}.dat'\n"
    lines[16] = f"  'Model_1/{directory}/Teff_Y+K_{mass}.dat'\n"
    lines[17] = f"  'Model_1/{directory}/Temp_Y+K_{mass}.dat'\n"
    lines[18] = f"  'Model_1/{directory}/Star_Y+K_{mass}.dat'\n"

    # Save to a temp file for this mass
    with open(temp_input, "w") as file:
        file.writelines(lines)

    return temp_input

def run_nscool(input_file):
    child = pexpect.spawn(f"./{NSCOOL_EXECUTABLE}")
    child.expect("Input master file =")
    child.sendline(input_file)
    child.expect(pexpect.EOF)

def main():
    import sys
    if len(sys.argv) != 3:
        print("Usage: python run_nscool.py <OutputDirectory> <ProfileSubdir>")
        return

    directory = sys.argv[1]
    profile_dir = sys.argv[2]

    compile_code()
    os.makedirs(f"Model_1/{directory}", exist_ok=True)

    for I in MASS_LIST:
        mass = str(Decimal(I) / 100)

        # Clean output files
        for out_type in ["Teff", "Temp", "Star"]:
            path = f"Model_1/{directory}/{out_type}_Y+K_{mass}.dat"
            if os.path.exists(path):
                os.remove(path)

        # Prepare new .in file
        input_file = prepare_input_file(mass, directory, profile_dir)

        # Run NSCool
        run_nscool(os.path.basename(input_file))

if __name__ == "__main__":
    main()
