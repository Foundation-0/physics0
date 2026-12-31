"""Independently derive the expected records after a new search."""
from verify_manybody_sdp_exact import assemble,ROOT
(ROOT/'receipts.json').write_text(assemble()+'\n')
