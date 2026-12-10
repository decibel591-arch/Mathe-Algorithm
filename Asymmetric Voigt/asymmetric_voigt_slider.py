import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider
from scipy.special import wofz, erf

# Initial values
av_initial = 0.498622
df_percent_initial = 62.0
g_initial = 0.841934
gamma_initial = 0.200632
xrange_initial = 2.0


# Asymmetric Voigt function
def asymmetric_voigt(x, sigma_av, df_percent, sigma_g, gamma):

    sigma_df = (df_percent / 100) * sigma_av

    sigma_x = sigma_av - (sigma_df / 2) * erf(x / sigma_g)

    z = (x + 1j * gamma) / (sigma_x * np.sqrt(2))

    V = np.real(wofz(z)) / (sigma_x * np.sqrt(2 * np.pi))

    return V


# Initial graph
x = np.linspace(-xrange_initial, xrange_initial, 600)

y = asymmetric_voigt(
    x, av_initial, df_percent_initial,
    g_initial, gamma_initial
)

fig, ax = plt.subplots(figsize=(7, 4.5))
plt.subplots_adjust(bottom=0.43)

line, = ax.plot(x, y, linewidth=2)

ax.set_xlabel("x")
ax.set_ylabel("V(x)")
ax.set_title("Asymmetric Voigt function")
ax.grid(True)


# Slider positions
ax_av = plt.axes([0.22, 0.34, 0.65, 0.025])
ax_df = plt.axes([0.22, 0.27, 0.65, 0.025])
ax_g = plt.axes([0.22, 0.20, 0.65, 0.025])
ax_gamma = plt.axes([0.22, 0.13, 0.65, 0.025])
ax_x = plt.axes([0.22, 0.06, 0.65, 0.025])


# Sliders
slider_av = Slider(ax_av, "sigma_av", 0.2, 1.0,
                   valinit=av_initial)

slider_df = Slider(ax_df, "sigma_df (%)", 0, 150,
                   valinit=df_percent_initial)

slider_g = Slider(ax_g, "sigma_g", 0.2, 2.0,
                  valinit=g_initial)

slider_gamma = Slider(ax_gamma, "gamma", 0.0, 1.0,
                      valinit=gamma_initial)

slider_x = Slider(ax_x, "x range", 0.5, 5.0,
                  valinit=xrange_initial)


# Update graph
def update(val):

    av = slider_av.val
    df_percent = slider_df.val
    g = slider_g.val
    gamma = slider_gamma.val
    xr = slider_x.val

    x = np.linspace(-xr, xr, 600)

    y = asymmetric_voigt(
        x, av, df_percent, g, gamma
    )

    line.set_xdata(x)
    line.set_ydata(y)

    ax.set_xlim(-xr, xr)
    ax.set_ylim(0, max(y) * 1.1)

    sigma_df = (df_percent / 100) * av

    ax.set_title(
        f"Asymmetric Voigt: sigma_df = {sigma_df:.4f}"
    )

    fig.canvas.draw_idle()


# Connect sliders
for slider in [
    slider_av, slider_df, slider_g,
    slider_gamma, slider_x
]:
    slider.on_changed(update)

plt.show()
