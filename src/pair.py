"""Create the coupled solid contact before querying its named wall in the next Cortex call."""
import os,sys
from pathlib import Path
sys.path.insert(0,str(Path(os.environ['FLUENT_PROD_DIR'])/'cortex/pylib'))
import flsetup
flsetup.insert_pyfluent_module_path()
from flapi.flproxy import Proxy
from flapi.generated.solver.settings_252 import root
pair_root=root()
pair_root.set_flproxy(Proxy)
pair_root.setup.models.energy.enabled=True
interface=pair_root.setup.mesh_interfaces
interface.enforce_coupled_wall_between_solids=True
interface.create_manually(name='contact',zone_list_1=['foot'],zone_list_2=['deck'],matching=False,ignore_area_difference=False)
