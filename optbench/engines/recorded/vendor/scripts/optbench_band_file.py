"""The band file of a GPRidge driver, for the band runner of OptBench.

The revision campaign adds this module to its OptBench tree as
optbench/gpridge_band_file.py, and the band runner of that tree calls it
(scripts/revision_campaign.py, write_overlay). One OptBench revision so runs and
checks every GPRidge revision of a campaign or a bisection.
"""

from __future__ import annotations

import re
import shutil
import subprocess

# Since GPRidge 1.0.0 the driver keeps its band in the CON output and writes the
# whole band to --output on request only. The walk from the saddle to both
# endpoints follows the search by default and measures a Hessian; the cells stop
# on the force alone.
REQUESTS = (("--full-h5", "true"), ("--irc-certificate", "false"))


def driver_arguments(binary: str) -> list[str]:
    """The requests above that the help of this driver lists.

    A name that is no program lists nothing. A driver that cannot print its help
    cannot search either, and its error stops the cell.
    """
    program = shutil.which(binary)
    if program is None:
        return []
    listed = subprocess.run([program, "--help"], check=True, text=True,
                            stdout=subprocess.PIPE).stdout
    return [word for option, value in REQUESTS
            if re.search(rf"^\s*{re.escape(option)}\b", listed, re.MULTILINE)
            for word in (option, value)]


def band_layout(band):
    """The datasets that the runner checks, from either layout of band.h5.

    The runner reads summary/max_energy_image and one group converged/<image>.
    Since GPRidge 1.0.0 the file holds one row per image under path and the
    index of the saddle under metadata.
    """
    if "path" not in band:
        return band
    path = band["path"]
    images = {f"converged/{image}": {"positions": path["images"][image],
                                     "energy": path["energies"][image],
                                     "gradient": path["gradients"][image]}
              for image in range(len(path["energies"]))}
    return {"summary/max_energy_image": band["metadata/max_energy_image"], **images}
