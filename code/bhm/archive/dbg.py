# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/dbg.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/dbg.py).
# ============================================================
import sys; sys.argv=['x','0.1','0.45','1']
exec(open('shoot2run.py').read().split("T0=time.time()")[0])
ser=Series(rh,0.4*rh,N); print('BH guess series residual (raw):',np.abs(ser.F(sh.dh)).max())
ser2=Series(rc,0.08,N); print('cosmo guess series residual (raw):',np.abs(ser2.F(sh.dc)).max())
try:
    Xh,e1,st1=sh.side_h(u0[:4]); print('side h: err',e1,'status',st1,'X',np.round(Xh,4))
except Exception as ex: print('side h exception',ex)
try:
    Xc,e2,st2=sh.side_c(u0[4],u0[5:]); print('side c: err',e2,'status',st2,'X',np.round(Xc,4))
except Exception as ex: print('side c exception',ex)
