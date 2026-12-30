set -e
export C305_TESTS=test_slice22
python3 vault/prototypes/cycle305_compiler.py seed base O1 noline ic
python3 vault/prototypes/cycle305_compiler.py edit base O1 noline ic
export C305_TESTS=test_slice72_variable_mass_world
python3 vault/prototypes/cycle305_compiler.py seed base O1 noline
python3 vault/prototypes/cycle305_compiler.py edit base O1 noline
