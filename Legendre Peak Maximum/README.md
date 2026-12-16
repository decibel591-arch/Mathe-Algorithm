# Cubic peak maximum fit

In the limit a peak maximum is quadratic about the maximum.  But it is more practical, a better approach, to fit to a cubic and solve for the maximum:  Assume the peak is asymmetric.  

<img width="567" height="409" alt="PeakMaxFit" src="https://github.com/user-attachments/assets/87fedfe8-f9f7-4041-a57f-afd074e8995f" />. 

[Download ROOT Code file](https://github.com/user-attachments/files/35517078/LgndrPkMx.txt) for peak fit.  

Uses data file from Legendre Smooth.   

Start Root in a terminal

load code

    .L LgndrPkMx.txt

command

     LgndrMax("trial.dta", 5, 143)

first argument is file with data, second argument defines the fit window (size 5+2*iow points) and third the window centre. 

[Download Python Script](https://github.com/user-attachments/files/35520460/LgndrMax.zip) and data.

    Python3 LgndrMax.py "trial.dta" 5 143

Download Chat and Grok improved routine a better treatment of errors and a very nice star
[LgndrMax.py](https://github.com/user-attachments/files/36425634/LgndrMax.py) same command as above

<img width="900" height="600" alt="LgndrMax" src="https://github.com/user-attachments/assets/af743fd9-f2ee-4bc3-a2c1-988d904f04ba" />











