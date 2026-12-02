# "Asymmetric Voigt"
  The Voigt profile is often used for spectral peak fitting.  However, many peaks are asymmetric.  

  An "Asymmetric Voigt" profile  is obtained by substituting a Gaussian width defined by 
  
 $`
  \sigma(x) = \sigma_{\mathrm{av}}+\sigma_{\mathrm{df}}/2-\sigma_{\mathrm{df}}\left[ 1-\rm{erfc}(\frac{x}{\sigma_{g}})/2 \right]
`$

  in the Voigt function.  Where  $`\sigma_{\mathrm{av}}`$ is the average of the limiting values and $`\sigma_{\mathrm{df}}`$ the difference.  
  
  For small $`\sigma_{\mathrm{df}}`$ the shift in peak maximum (from Grok, Claude and ChatGPT) is given by

$`
  \Delta x_{\mathrm{shf}}\approx +\sigma_{\mathrm{df}}/2-\sigma_{\mathrm{df}}\left[ 1-\rm{erfc}(\frac{x}{\sigma_{g}})/2 \right]
  `$
  
  Convolution with a $\sigma$-independent Lorentzian commutes with $\partial_\sigma$ and $\partial_x^2$, so the same identity holds for the full Voigt profile: $V_\sigma = \sigma _{av}$, independent of $\gamma$. Hence

This sentence uses $\` and \`$ delimiters to show math inline: 

$`\sqrt{3x-1}+(1+x)^2`$





