💬 **Have questions or suggestions about the repository?**
click on decibel591-arch top left scroll down to "Welcome to Decibel" and congratulate yourself, as I believe this is the only way

# "Asymmetric Voigt"
  The Voigt profile is often used for spectral peak fitting.  However, many peaks are asymmetric.  

  An "Asymmetric Voigt" profile  is obtained by substituting a Gaussian width defined by 
  
 $`
  \sigma(x) = \sigma_{\mathrm{av}}+\sigma_{\mathrm{df}}/2-\sigma_{\mathrm{df}}\left[ 1-\rm{erfc}(\frac{x}{\sigma_{g}})/2 \right]
`$

  in the Voigt function.  Where  $`\sigma_{\mathrm{av}}`$ is the average of the limiting values and $`\sigma_{\mathrm{df}}`$ the difference.  
  <br>
Download ChatGPT's Python visulisation with sliders [asymmetric_voigt_slider.py](https://github.com/user-attachments/files/36206395/asymmetric_voigt_slider.py) ,     $`\sigma_{\mathrm{av}}`$ is fixed at 0.5.  
<img width="354" height="430" alt="slider" src="https://github.com/user-attachments/assets/d7ede292-be8e-4d2e-a101-0da7a999ddb0" />
<br>

     python3 asymmetric_voigt_slider.py

<br><br>
  For small $`\sigma_{\mathrm{df}}`$ the leading shift in peak maximum (from Grok, Claude and ChatGPT) is given by

$`
  \Delta x_{\mathrm{shf}}\approx \sigma_{\mathrm{df}} \sigma_{\mathrm{av}}/(\text{√} \pi \sigma_{g})
`$
  
  Using Mathematica and a series expansion of the derivative the peak shift was given by
  
  $`
  \Delta x_{\mathrm{shf}}\approx \text{√} \pi\sigma_{g} \sigma_{\mathrm{df}} \sigma_{\mathrm{av}}/(\pi\sigma_{g}^2+2 \sigma_{\mathrm{df}}^2)
`$
<!--   \Delta x_{\mathrm{shf}}\approx \sqrt{\pi} \sigma_{g} \sigma_{\mathrm{df}} \sigma_{\mathrm{av}}/(\pi\sigma_{g}^2+2 \sigma_{\mathrm{df}}^2)--!>

The latter is found to be more accurate using AI and a numerical comparison.  
<br><br>     
  This shift and lineshape was used in the earlier OPEN access publication "A core-level electron spectroscopy study of gas-phase 1,2,3-benzotriazole and methyl derivatives" Sven Bölke, Christophe Nicolas, John Bozek, Heiko Peisert and David R. Batchelor
Beilstein J. Nanotechnol. 2026, 17, 1282–1289. doi:10.3762/bjnano.17.88
<br><br>
 https://doi.org/10.3762/bjnano.17.88
<br>and Support Information <br>
 https://www.beilstein-journals.org/bjnano/articles/17/88/downloads#suppInfo
<br><br>

<a href="https://github.com/user-attachments/files/35801060/asymmetric_voigt.py">Download CHAT gpt's</a> Python3 Code implementation with fit example<img width="800" height="500" alt="Figure_1" src="https://github.com/user-attachments/assets/fad6b02e-6427-4cb8-8174-a23e2165b884" />
<br> The above does not include correction for the peak maximum

<br><br>

<!--ChatGPT, finds numerically, without the noise, the peak max at 0.096739844644 eV and calculates the two peak max from above as 0.105785 and 0.0970933025.--!>
ChatGPT says.  The peak max is at 0.09673 (found numerically without the noise contribution) and calculates the two peak max from above as 0.10578 and 0.09709. The second is the better approximation (further work to be added).
<br><br> From Claude, Grok and ChatGPT the FWHM and mean are found as <br><br>

<!-- This is a comment and will not be displayed  -->

```math
\mathrm{FWHM}
\approx
\frac14\left[
2\Gamma
+ \sqrt{\Gamma^{2}+32\ln 2\Bigl(\sigma_{\mathrm{av}}-\tfrac12\sigma_{\mathrm{df}}\Bigr)^{2}}
+ \sqrt{\Gamma^{2}+32\ln 2\Bigl(\sigma_{\mathrm{av}}+\tfrac12\sigma_{\mathrm{df}}\Bigr)^{2}}
\right]
```
and

```math
\begin{aligned}
\bar{x}_{mean}
\approx
{}&-\frac{\sigma_{\rm df}\sigma_{\rm av}}
{\sqrt{\pi(2\sigma_{\rm av}^{2}+\sigma_g^{2})}}
\\[6pt]
&\times\Bigg\{
\left[
1+
\frac{\sigma_g^{2}}{2\sigma_{\rm av}^{2}+\sigma_g^{2}}
\left(
1+\frac{2\gamma^{2}}
{2\sigma_{\rm av}^{2}+\sigma_g^{2}}
\right)
\right]
\\
&\quad\times
\exp\left(
\frac{\gamma^{2}}
{2\sigma_{\rm av}^{2}+\sigma_g^{2}}
\right)
\mathrm{erfc}\left(
\frac{\gamma}
{\sqrt{2\sigma_{\rm av}^{2}+\sigma_g^{2}}}
\right)
-\frac{2\sigma_g^{2}\gamma}
{\sqrt{\pi}(2\sigma_{\rm av}^{2}+\sigma_g^{2})^{3/2}}
\Bigg\}.
\end{aligned}
```
<br><br>
From Grok and Claude defining a relative asymmetry as 
```math
  \alpha=\frac{\sigma_{\mathrm{df}}}{\sigma_{\mathrm{av}}}.
```
the integral, area, of the Voigt function can be expressed as a Taylor expansion 
```math
 I(\alpha)
  =
  1
  +
  c_2'\,\alpha^2
  +
  c_4'\,\alpha^4
  +
  \mathcal{O}(\alpha^6).
```
<br>
odd powers in the expansion are zero as the perturbation of the width is an odd function.  So no linear only quadratic and quartic terms remain.  For the values used above the error is less than 0.5%
<br><br>
<br><br>

# "Extrinsic loss" 

The above does not include an extrinsic loss background, for example a Doniach-Šunjić line shape with loss as in a 
metal.  The figure shows 
such a line shape fitted with an Asymmetric Voigt plus a simple single extrisic loss (is incorrect, the transport is not  included fully) as described by Hesse/Tougaard: A Shirley background does not work, note that Hesse parameter is pushed to zero- is being further pursued  

<img width="900" height="800" alt="DsAvGssTgrdHss" src="https://github.com/user-attachments/assets/c7b4232e-2142-4ee3-aabf-cfcf357a9d4f" />

<br><br>

Download code chiefly from Claude (also Chat and Grok) [DsAvGssTgrdHssFt.py](https://github.com/user-attachments/files/36818822/DsAvGssTgrdHssFt.py)




