# MappingProject2026

![Logo](Assets/Logo.png)

The following code is being made in the 2026 project of the first year of bioinformatic master degree.
The code lets you use a SAM file and counts differents reads and do multiples analysis such as CIGAR analysis as well as pairs analysis.

To use the program, you'll need a SAM File that you have to put as in input as well as the program itself. (which you can download).

In a linux terminal, use the following BASH command :

```python3 MappingProject2026.py -i your_file.sam -o name.txt```
```python3 MappingProject2026.py --input your_file.sam --output summary.txt```

Make sure that you have a correct input to launch the program or else, it will crashes. (a message will be displayed).

After using the programm, you'll receive a output ('-o') in a summary file with all the informations you got for that specific SAM file. Those informatons contains all reads, their datas and the analysis that has been done.

***Note : The output format will be displayed with the name you chosed.***

**Here's a example :**

```text
===== SUMMARY =====

Total unmapped reads: 1287
Total partially mapped reads: 135
Total Pairs with one mapped and one not : 0
Total Pairs with one mapped and one partially mapped : 135

Global cigar mutation observed :
Alignment Match : 94.0
Insertion : 1.5
Deletion : 1.0
Soft Clipping : 2.5
Hard Clipping : 0.0
Skipped region : 0.0
Padding : 0.0
Sequence Match : 0.8
Sequence Mismatch : 0.2
```

You will also get every single other independant file so you can check each data individually.

Made by GRONDIN Tom and BOUZANQUET Guillian 

Université de Montpellier  

M1 BioInformatique 2026-2027 
 
***Some AI has been used, to do troubleshooting as well as fixing some issues with the code.***  
