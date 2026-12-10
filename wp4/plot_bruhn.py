import config as cfg
import matplotlib.pyplot as plt
import numpy as np

fig, (ax_kt, ax_kbry, ax_kty) = plt.subplots(1, 3, figsize=(15, 4))

W_over_D_values = np.linspace(1, 4.3, 20)
for curve in [1, 2, 3, 4, 5, 6, 7]:
	kt_values = []
	for W_over_D in W_over_D_values:
		kt_values.append(cfg.Kt(W_over_D, curve))
	ax_kt.plot(W_over_D_values, kt_values, label=f"Curve {curve}")

ax_kt.set_xlabel('W/D')
ax_kt.set_ylabel('Kt')
ax_kt.legend()

e_over_D_values = np.linspace(0, 4, 20)
for t_over_D in [0.06, 0.08, 0.1, 0.12, 0.15, 0.2, 0.3, 0.4, 0.6]:
	kbry_values = []
	for e_over_D in e_over_D_values:
		kbry_values.append(cfg.Kbry(e_over_D, t_over_D))
	ax_kbry.plot(e_over_D_values, kbry_values, label=f"t/D = {t_over_D}")

ax_kbry.set_xlabel('e/D')
ax_kbry.set_ylabel('Kbry')
ax_kbry.legend()

aav_over_abr_values = np.linspace(0, 1.4, 20)
kty_values = []
for aav_over_abr in aav_over_abr_values:
	kty_values.append(cfg.Kty(aav_over_abr))
ax_kty.plot(aav_over_abr_values, kty_values, label=f"Curve 3")

ax_kty.set_xlabel('Aav/Abr')
ax_kty.set_ylabel('Kty')
ax_kty.legend()

fig.tight_layout()
plt.show()