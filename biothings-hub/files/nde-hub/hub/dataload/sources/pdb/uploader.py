import re

from hub.dataload.nde import NDESourceUploader
from utils import as_list

# PDB is only in scope for NIAID: keep entries with an infectious agent, or
# funded by NIAID (allergy and immunology structures have no infectious agent).
# A funder curated from NIH RePORTER carries NIAID's ROR id; one standardized
# against CrossRef carries NIAID's CrossRef funder id; a grant neither knows
# keeps the funder name PDB gave.
NIAID_IDS = ("043z4tv69", "100000060")
NIAID_NAME = re.compile(r"national institutes? of allergy and infectious diseases?|\bniaid\b")


def is_niaid(funder):
    """Whether a funding entry's funder is NIAID, by its ROR or CrossRef id or its name."""
    if not isinstance(funder, dict):
        return False
    if any(niaid_id in str(funder.get("identifier") or "") for niaid_id in NIAID_IDS):
        return True
    return bool(NIAID_NAME.search(str(funder.get("name") or "").casefold()))


class PDB_Uploader(NDESourceUploader):
    name = "pdb"

    def post_process(self, doc):
        in_scope = doc.get("infectiousAgent") or any(
            is_niaid(funder)
            for funding in as_list(doc.get("funding"))
            if isinstance(funding, dict)
            for funder in as_list(funding.get("funder"))
        )
        return doc if in_scope else None
