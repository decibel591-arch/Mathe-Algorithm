# "Asymmetric Voigt"
  The Voigt profile is often used for spectral peak fitting.  However, many peaks are asymmetric.  

  An "Asymmetric Voigt" profile  is obtained by substituting a Gaussian width defined by 
  
 $`
  \sigma(x) = \sigma_{\mathrm{av}}+\sigma_{\mathrm{df}}/2-\sigma_{\mathrm{df}}\left[ 1-\rm{erfc}(\frac{x}{\sigma_{g}})/2 \right]
`$

  in the Voigt function.  Where  $`\sigma_{\mathrm{av}}`$ is the average of the limiting values and $`\sigma_{\mathrm{df}}`$ the difference.  
  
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

<br>
<br>
     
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
ChatGPT says.  The peak max is at 0.09673 (found numerically without the noise contribution) and calculates the two peak max from above as 0.10578 and 0.09709.  <br><br> From Grok and ChatGPT the FWHM and mean are found as <br><br>

<!-- This is a comment and will not be displayed  -->



```math
\begin{aligned}
f_V^{\mathrm{asym}}
&\approx
\frac{\sigma_{\mathrm{av}}}{4\Bigl[\sigma_{\mathrm{av}}^{2}-\bigl(\tfrac12\sigma_{\mathrm{df}}\bigr)^{2}\Bigr]}
\times
\Biggl\{
\\[0.6em]
&\quad
\Biggl[
2\Gamma
+ \sqrt{\Gamma^{2}+32\ln 2\Bigl(\sigma_{\mathrm{av}}-\tfrac12\sigma_{\mathrm{df}}\Bigr)^{2}}
+ \sqrt{\Gamma^{2}+32\ln 2\Bigl(\sigma_{\mathrm{av}}+\tfrac12\sigma_{\mathrm{df}}\Bigr)^{2}}
\Biggr]
\sigma_{\mathrm{av}}
\\[0.8em]
&\quad
+
\tfrac12
\Biggl[
\sqrt{\Gamma^{2}+32\ln 2\Bigl(\sigma_{\mathrm{av}}-\tfrac12\sigma_{\mathrm{df}}\Bigr)^{2}}
-
\sqrt{\Gamma^{2}+32\ln 2\Bigl(\sigma_{\mathrm{av}}+\tfrac12\sigma_{\mathrm{df}}\Bigr)^{2}}
\Biggr]
\sigma_{\mathrm{df}}
\Biggr\}.
\end{aligned}
```
and

```math
\begin{aligned}
\bar{x}_{PV}^{(1)}
={}&-\frac{\sigma_{\rm df}\sigma_{\rm av}}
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
<!--
f_V^{\mathrm{asym}}
\approx
\frac{\sigma_{\mathrm{av}}}{4\Bigl[\sigma_{\mathrm{av}}^{2}-\bigl(\tfrac12\sigma_{\mathrm{df}}\bigr)^{2}\Bigr]}
\times
\Biggl\{
\\[0.6em]


&\quad
\Biggl[
2\Gamma
+ \sqrt{\Gamma^{2}+32\ln 2\Bigl(\sigma_{\mathrm{av}}-\tfrac12\sigma_{\mathrm{df}}\Bigr)^{2}}
+ \sqrt{\Gamma^{2}+32\ln 2\Bigl(\sigma_{\mathrm{av}}+\tfrac12\sigma_{\mathrm{df}}\Bigr)^{2}}
\Biggr]
\sigma_{\mathrm{av}}
\\[0.8em]
&\quad
+
\tfrac12
\Biggl[
\sqrt{\Gamma^{2}+32\ln 2\Bigl(\sigma_{\mathrm{av}}-\tfrac12\sigma_{\mathrm{df}}\Bigr)^{2}}
-
\sqrt{\Gamma^{2}+32\ln 2\Bigl(\sigma_{\mathrm{av}}+\tfrac12\sigma_{\mathrm{df}}\Bigr)^{2}}
\Biggr]
\sigma_{\mathrm{df}}
&\Biggr\}
--!>
