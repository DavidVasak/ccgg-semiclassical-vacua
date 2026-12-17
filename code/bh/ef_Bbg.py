# === CCGG semiclassical vacua, draft V12 ===
# bh/ef_Bbg.py
# Vacuum B as background for ef_count
# Paper:  Sec. 5.5
# Method: Small helper loading Bout.pkl.
# Run:    python3 ef_Bbg.py   (from code/bh/)
# ============================================================
_B=pickle.load(open('Bout.pkl','rb'))
Hs=_B['H']
bg={h:1-Hs**2*r**2,sg:sp.Integer(-1),a1:_B['conn']['a1'],a2:_B['conn']['a2'],P:_B['conn']['P'],Q:_B['conn']['Q']}
