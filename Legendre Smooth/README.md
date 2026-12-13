[GrkImprvdLgndrSmth.py](https://github.com/user-attachments/files/36287290/GrkImprvdLgndrSmth.py)
# Sliding Legendre window

Uses a sliding window of a Legendre polynomial fit.  

[Download Code and data file](https://github.com/user-attachments/files/35157926/CodeData.zip)

Start Root in a terminal

load code

    .L LgndrSmth.txt

command

     LgndrSld("trial.dta", 3, 5)

first argument is file (for the example trial.dta) with data, second is maximum polynomial degree (0lg -1) and last the size of smoothing window (2*wnd-1).  

<img width="555" height="400" alt="LegSmth" src="https://github.com/user-attachments/assets/ce2b481e-fe91-4a1a-942c-59be83d42366" />

The Figure show that although the smoothing window is large the sharpness of feaures is retained.

<img width="555" height="400" alt="TopHat" src="https://github.com/user-attachments/assets/8baec037-1981-4934-aa79-43de64466e41" />

This is not the case for a sliding TopHat: The peaks start to broaden and reduce in intensity for a relatively narrow window. 


[Download Python script](https://github.com/user-attachments/files/35217044/LgndrSmth.py)


Python script command

     Python3 LgndrSmth.py "trial.dta" 5 11

<img width="500" height="350" alt="PythonFigure" src="https://github.com/user-attachments/assets/09db6160-b472-463c-95e7-7c894f1e383f" />

## Algorhythm  

The code fits a sum of Legendre polynomials to a sliding data window.  The polynomial coefficients are calculated from a simple Simpsons rule integration.  
<br><br>
<br><br>
<br><br>
Groks improved Python script

     Python3 GrkImprvdLgndrSmth.py "trial.dta" 4 11 

Download [GrkImprvdLgndrSmth.py](https://github.com/user-attachments/files/36287396/GrkImprvdLgndrSmth.py)

<img width="1200" height="600" alt="Fig1b" src="https://github.com/user-attachments/assets/3a6051c8-5c3d-4f12-93ad-5a18b5056c1e" />



