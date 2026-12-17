# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/ef_Bbg.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/ef_Bbg.py).
# ============================================================
_B=pickle.load(open('Bout.pkl','rb'))
Hs=_B['H']
bg={h:1-Hs**2*r**2,sg:sp.Integer(-1),a1:_B['conn']['a1'],a2:_B['conn']['a2'],P:_B['conn']['P'],Q:_B['conn']['Q']}
