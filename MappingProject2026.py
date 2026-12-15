#!/usr/bin/python3
#-*- coding : utf-8 -*-


#__authors__ = ("GRONDIN Tom", "BOUZANQUET Guillian")
#__contact__ = ("tom.grondin@etu.umontpellier.fr","guillain.bouzanquet@etu.umontpellier.fr")
#__version__ = "0.5.0"
#__date__ = "15/12/2026"
#__licence__ ="This program is free software: you can redistribute it and/or modify
#        it under the terms of the GNU General Public License as published by
#        the Free Software Foundation, either version 3 of the License, or
#        (at your option) any later version.
#        This program is distributed in the hope that it will be useful,
#        but WITHOUT ANY WARRANTY; without even the implied warranty of
#        MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#        GNU General Public License for more details.
#        You should have received a copy of the GNU General Public License
#        along with this program. If not, see <https://www.gnu.org/licenses/>."


     
    ### OPTION LIST:
        ##-h or --help : help information
        ##-i or --input: input file (.sam)
        ##-o or --output: output name files (.txt)

    #Synopsis:
        ##SamReader.py -h or --help # launch the help.
        ##SamReader.py -i or --input <file> # Launch SamReader to analyze a samtools file (.sam) and print the result in the terminal
        ##SamReader.py -i or --input <file> -o or --output <name> # Launch SamReader to analyze a samtools file (.sam) and print the result in the file called <name>
  


############### IMPORT MODULES ###############

import os, sys, re, argparse


############### FUNCTIONS TO :

## 1/ Check, 
#On définit une nouvelle fonction, pour cela on vérifie tout d'abord si le fichier existe.
#On vérif aussi si le fichier possède la bonne extension sinon ça sort du programme, de même pour le nombre de colonnes
#L'info est passée ensuite à la partie suivante (faut qu'on voit après comment on compile le tout).

def checkFileSAM(file): 
    
    if not os.path.isfile(file):                      
        print("Erreur : Le fichier placé en paramètre n'existe pas.")
        exit()

    if not re.search(r".sam$", file):               
        print("Erreur : Le fichier donné n'est pas un '.sam', fin du programme.")
        exit()

    with open(file, "r") as fd:
        for ligne in fd:

            if not ligne.startswith("@") and ligne.strip() != "":   
                cols = ligne.rstrip("\r\n").split("\t")

                if len(cols) < 11:                    
                    print("Erreur : une ligne a moins de 11 colonnes.")
                    exit()

    print("Le fichier rentré est correct, début de l'extraction des données et des analyses...")

## 2/ Read, 

#besoin de return des fichiers adaptés aux code deja fourni
#unmapped() attend une liste de ligne de fichier sam donc a priori return  une liste
#readCigar() attend en entrée une chaine de cigar donc il faut une fonction différente (!)
#besoin de checker chaque debut de ligne, on ne veut pas les headers commencant par @

#Compter nb ligne (inutile finalement)
#def count_line(pathtofile):
#    with open(pathtofile, "r") as f:
#        return sum(1 for line in f)

#tester si le premier caractère est un "@"
def is_header(ligne):
    return ligne.startswith('@')
    
    
#read qui renvoie une liste de ligne pour unmapped()
def read(pathtofile):

    with open(pathtofile, 'r') as file:
        i = 0
        liste = []
        while (i != "") :
            i = file.readline()
            if i != "" and not is_header(i):
                liste.append(i)
    return liste

#bloc qui renvoie une liste de cigar pour readCigar()
def liste_cigar(pathtofile):

    sam = read(pathtofile)
    liste = []
    taille = len(sam)
    for i in range(taille) :
        ligne = sam[i]
        champs = ligne.split('\t')
        liste.append(champs[5])
    return liste

#Bloc qui renvoie une liste de paire de ligne
def liste_pairs (liste):
    pairs = {}
    for ligne in liste:
        cols = ligne.split("\t")
        flag = int(cols[1])
        if flag & 0x1:
            pairs.setdefault(cols[0], []).append(ligne)

    pairs = []
    for nom in pairs:
        if len(pairs[nom]) == 2:
            pairs.append(pairs[nom])
    return pairs

## 3/ Store,
#On récupère les fichiers de Read (sam_lines) dans le store, puis on casse les colonnes pour récupérer chaque informations 
#Dans un dictionnaire.
def StoreFile(sam_lines) : 
    Donnees = [] 
    for line in sam_lines: 
        cols = line.split("\t")
        Donnees.append({   
        "qname": cols[0], 
        "flag": int(cols[1]), 
        "cigar": cols[5], 
        "seq": cols[9]
        })
    return Donnees

## 4/ Analyse git 

#### Convert the flag into binary ####
def flagBinary(flag) :

    flagB = bin(int(flag)) # Transform the integer into a binary.
    flagB = flagB[2:] # Remove '0b' Example: '0b1001101' > '1001101'
    flagB = list(flagB) 
    if len(flagB) < 12: # Size adjustement to 12 (maximal flag size)
        add = 12 - len(flagB) # We compute the difference between the maximal flag size (12) and the length of the binary flag.
        for t in range(add):
            flagB.insert(0,'0') # We insert 0 to complete until the maximal flag size.
    return flagB

#### Analyze the unmapped reads (not paired) ####
def toStringOutput(line):
    col_line = line.split("\t")
    output = ">" + col_line[0] + "\n" + col_line[9] + "\n"
    return output

#### Analyze the unmapped reads (not paired) ####
def unmapped(sam_line):
    
    unmapped_count = 0
    with open ("only_unmapped.fasta", "a+") as unmapped_fasta, open("summary_unmapped.txt", "w") as summary_file:
        for line in sam_line:
            col_line = line.split("\t")
            flag = flagBinary(col_line[1])

            if int(flag[-3]) == 1:
                unmapped_count += 1
                unmapped_fasta.write(toStringOutput(line))

        summary_file.write("Total unmapped reads: " + str(unmapped_count) + "\n") 
        return unmapped_count

#### Analyze the partially mapped reads ####
def partiallyMapped(sam_line):
    
    partially_mapped_count = 0

    with open ("only_partially_mapped.fasta", "a+") as partially_mapped_fasta, open("summary_partially_mapped.txt", "w") as summary_file:
        for line in sam_line:
            col_line = line.split("\t")
            flag = flagBinary(col_line[1]) # We compute the same 

            if int(flag[-2]) == 1: 
                if col_line[5] != "100M":
                    partially_mapped_count += 1
                    partially_mapped_fasta.write(toStringOutput(line))

        summary_file.write("Total partially mapped reads: " + str(partially_mapped_count) + "\n") 
        return partially_mapped_count

#### Analyze pairs with one mapped read and one not ####
# L'objectif ici est de rajouter les codes des derniers cas pour les reads.
# Ici, le code OneMappedOneNot pour un read mappé et un read non mappé est utilisé (basé sur les codes précédents.)
# Cependant, cette fois ci , il faut ajouter plus de conditions, car on analyse des paires et non des reads seuls.
def OneMappedOneNot(sam_line):
    
    one_mapped_one_not_count = 0

    with open("OneMappedOneNot.fasta", "a+") as fasta_out, open("one_mapped_one_not.txt", "w") as summary_file:
        for line1, line2 in sam_line:
            col_line1 = line1.split("\t")
            col_line2 = line2.split("\t")
            flag = flagBinary(col_line1[1])
            flag2 = flagBinary(col_line2[1]) 

            #On fait les divers cas (1 mappé et non, et inversement.)
            read1_full = int(flag[-3]) == 0 and col_line1[5] == "100M"
            read2_unmapped = int(flag2[-3]) == 1
            read2_full = int(flag2[-3]) == 0 and col_line2[5] == "100M"
            read1_unmapped = int(flag[-3]) == 1

            if (read1_full and read2_unmapped) or (read2_full and read1_unmapped):
                one_mapped_one_not_count += 1
                fasta_out.write(toStringOutput(line1))
                fasta_out.write(toStringOutput(line2))


        summary_file.write("Total Pairs with one mapped and one not : " + str(one_mapped_one_not_count) + "\n") 
        return one_mapped_one_not_count

#### Analyze pairs with one fully mapped read and one partially mapped. ####

def OneMappedOnePartially(sam_line):

    one_mapped_one_partially_count = 0

    with open("OneMappedOnePartially.fasta", "a+") as fasta_out, open("one_mapped_one_partially.txt", "w") as summary_file:
        for line1, line2 in sam_line:
            col_line1 = line1.split("\t")
            col_line2 = line2.split("\t")
            flag = flagBinary(col_line1[1])
            flag2 = flagBinary(col_line2[1])

            #L'idée là c'est de se prendre les deux combinaisons possibles : TM+PM et PM+TM.
            read1_full = int(flag[-3]) == 0 and col_line1[5] == "100M"
            read1_partial = int(flag[-3]) == 0 and col_line1[5] != "100M"
            read2_full = int(flag2[-3]) == 0 and col_line2[5] == "100M"
            read2_partial = int(flag2[-3]) == 0 and col_line2[5] != "100M"

            if (read1_full and read2_partial) or (read2_full and read1_partial):
                one_mapped_one_partially_count += 1
                fasta_out.write(toStringOutput(line1))
                fasta_out.write(toStringOutput(line2))

        summary_file.write("Total Pairs with one mapped and one partially mapped : " + str(one_mapped_one_partially_count) + "\n")
        return one_mapped_one_partially_count

### Analyse the CIGAR = regular expression that summarise each read alignment ###
def readCigar(cigar): 
   
    ext = re.findall('\w',cigar) # split cigar 
    key=[] 
    value=[]    
    val=""

    for i in range(0,len(ext)): # For each numeric values or alpha numeric
        if (ext[i] == 'M' or ext[i] == 'I' or ext[i] == 'D' or ext[i] == 'S' or ext[i] == 'H' or ext[i] == "N" or ext[i] == 'P'or ext[i] == 'X'or ext[i] == '=') :
            key.append(ext[i])
            value.append(val)
            val = ""
        else :
            val = "" + val + ext[i]  # Else concatenate in order of arrival
    
    count_events = {}
    n = 0
    for k in key:   # Dictionnary contruction in range size lists              
        if k not in count_events.keys():    # for each key, insert int value
            count_events[k] = int(value[n])   # if key not exist, create and add value
            n += 1
        else:
            count_events[k] += int(value[n])  # inf key exist add value
            n += 1
    return count_events

### Analyse the CIGAR = regular expression that summarise each read alignment ###
def percentMutation(count_events):
        
    totalValue = 0 # Total number of mutations
    for v in count_events :
        totalValue += count_events[v]

    mutList = ['M','I','D','S','H','N','P','X','=']
    res = ""
    for mut in mutList : # Calculated percent of mutation if mut present in the dictionnary, else, percent of mut = 0
        if mut in count_events.keys() :
            res += (str(round((count_events[mut] * 100) / totalValue, 2)) + ";")
        else :
            res += ("0.00" + ";")
    return res

#Dans cette fonction, on calcule la moyenne des reads selon les évènements, match, insertion, délétion...
def globalPercentCigar():
    """
      Global representation of cigar distribution.
    """

#Voir pourquoi ce fichier spécifique : "outpuTable_cigar n'existe pas => A créer ?"
    
    #with open ("outpuTable_cigar.txt","r") as outpuTable, open("Final_Cigar_table.txt", "w") as FinalCigar:
        #nbReads, M, I, D, S, H, N, P, X, Egal = [0 for n in range(10)]

        #for line in outpuTable :
        #    mutValues = line.split(";")
        #   nbReads += 2
        #   M += float(mutValues[2])+float(mutValues[12])
        #   I += float(mutValues[3])+float(mutValues[13])
        #   D += float(mutValues[4])+float(mutValues[14])
        #   S += float(mutValues[5])+float(mutValues[15])
        #   H += float(mutValues[6])+float(mutValues[16])
        #   N += float(mutValues[7])+float(mutValues[17])
        #   P += float(mutValues[8])+float(mutValues[18])
        #   X += float(mutValues[9])+float(mutValues[19])
        #   Egal += float(mutValues[10])+float(mutValues[20])

        #FinalCigar.write("Global cigar mutation observed :"+"\n"
        #               +"Alignlent Match : "+str(round(M/nbReads,2))+"\n"
        #               +"Insertion : "+str(round(I/nbReads,2))+"\n"
        #               +"Deletion : "+str(round(D/nbReads,2))+"\n"
        #               +"Skipped region : "+str(round(S/nbReads,2))+"\n"
        #               +"Soft Clipping : "+str(round(H/nbReads,2))+"\n"
        #               +"Hard Clipping : "+str(round(N/nbReads,2))+"\n"
        #               +"Padding : "+str(round(P/nbReads,2))+"\n"
        #               +"Sequence Match : "+str(round(Egal/nbReads,2))+"\n"
        #               +"Sequence Mismatch : "+str(round(X/nbReads,2))+"\n")



#### Summarise the results ####

def Summary(summary_file):
#pas compris a quoi ça servait (lignes commentées mais pas effacées au cas où)
	#if summary_file in os.path.file():
	#	print("not done, have to do it after all files are good")


	with open (summary_file, "w") as file, open("summary_unmapped.txt", "r") as n1, open("summary_partially_mapped.txt", "r") as n2, open("one_mapped_one_not.txt", "r") as n3, open("OneMappedOnePartially.txt", "r") as n4, open("Final_Cigar_table.txt", "r") as n5:
		m1=n1.read()
		m2=n2.read()
		m3=n3.read()
		m4=n4.read()
		m5=n5.read()
		file.write(m1+"\n"+m2+"\n"+m3+"\n"+m4+"\n"+m5+"\n")



#### Main function ####

def main(argv):

    # Partie Arguments
    parser = argparse.ArgumentParser(description="SamReader.py")
    parser.add_argument("-i", "--input", help="Input SAM file")
    parser.add_argument("-o", "--output", help="Output file")
    args = parser.parse_args(argv)

    # Partie Check
    checkFileSAM(args.input)

    # Partie Read
    sam_lines = read(args.input)
    pairs = liste_pairs(sam_lines)

    # Partie Analyse (les fonctions pour chaque paires)
    unmapped(sam_lines)
    partiallyMapped(sam_lines)
    OneMappedOneNot(pairs)
    OneMappedOnePartially(pairs)

    # Partie Summary
    #Summary(args.output)


############### LAUNCH THE SCRIPT ###############

if __name__ == "__main__":
    main(sys.argv[1:])
