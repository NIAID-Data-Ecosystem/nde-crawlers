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
    identifiers = " ".join(str(funder.get(key) or "") for key in ("identifier", "url"))
    if any(niaid_id in identifiers for niaid_id in NIAID_IDS):
        return True
    names = [funder.get("name"), *as_list(funder.get("alternateName"))]
    return any(
        NIAID_NAME.search(" ".join(str(name).replace("&", "and").split()).casefold())
        for name in names
        if name
    )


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
