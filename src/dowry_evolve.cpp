/*************************************************************************************************
//This program can be used to evolve a CTRNN to solve the dowry problem. The parameters are as
//described in [1] except for a few changes in the mapping of the decay constants and mutation
//probability. Besides, explicit elitism has been employed in this code. the cut-off is hard-coded
//and good networks were evolved when it was set anywhere between 5% and 8%.
//The difference between this program and dowryevolveN1N2.cpp is that this program includes the
//extraneous range of value (460,500) between trials 61 and 70.
//The code base was including the idea of using sigmoid tables was adopted from one of Eduardo's
//samples present in:
// https://direct.sussex.ac.uk/mle/studydirect.php?dest_url=%2Fcourse%2Fview.php%3Fid%3D2237
/*************************************************************************************************/

#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include<math.h>
#include<float.h>
#include<limits.h>
#include<time.h>

 //---------------- evolution parameters
#define GENS            10000               // number of generations
#define PSIZE           50                   // population size
#define RECPROB        0.2                 // prob of recombination
#define MUTPROB 	   0.3

//---------------- fitness evaluation parameters
#define MUTRANGE	  0.3
#define TAURANGE	  2.8
#define BIASRANGE	  1.5
#define GAINRANGE	  7

 //---------------- euler integration parameters
#define TS               0.2                 // time step of the simulation

 //---------------- CTRNN parameters
#define NN          4                     // number of neurons
#define GSIZE       (NN*NN+2*NN+1)      // genome size
#define RANGE       5                     // range of weights [-5,5]

 //---------------- random generator parameters
#define IA       16807
#define IM       2147483647
#define AM       (1. /IM)
#define IQ       127773
#define IR       2836
#define NTAB    32
#define NDIV    (1+(IM-1)/NTAB)
#define EPS      1.2e-7
#define RNMX    (1.0-EPS)

//--------------- Trial parameters
#define NUMTRIALS 70
#define TRIALLENGTH 20
#define SEQRANGE 30
#define CLEARTS 2
#define CLEARSTEPS (int)(CLEARTS/TS)

#define ELITECUTOFF (int)(PSIZE/8)

 //----------------- function declarations
int main(void);
int evolve();
double evaluate(double Gen[], int print);
double simulate(double Tau[NN], double winner[NN][NN], double Bias[NN], double gain);
float ran1(long *idum);

void genTrials(int**,int[NUMTRIALS][TRIALLENGTH]);
void updRelRank(int*, int relRank[TRIALLENGTH], int);

void updPopRank(double popFitness[PSIZE], int popRank[PSIZE], double oldFit, double newFit, int pos);
void fillRank(double popFitness[PSIZE], int popRank[PSIZE]);
int selectParent(int popRank[PSIZE]);

double SIGMOID[20000];                           //look-up table for sigmoid function
long idum;                                            //seed for random number generator
int mark_template[SEQRANGE];

 /********************************************************************************************
* populates the sigmoid array, evolves the agent and writes the fitness per generation into
* a file - dowryFitN3.dat. This file is not as such used for analysis, but can potentially be used
* for the purpose.
********************************************************************************************/

int main(void){
       int i;
       idum=-time(0);

       for (i=0;i<20000;i++)
            SIGMOID[i]=1/(1+exp(-((double)(i-10000)/142.86)));

       for(i=0;i<SEQRANGE;i++)
       		mark_template[i]=0;

        evolve();
	return 0;
}

/********************************************************************************************
* Performs Inman's microbial algorithm with fitness evaluations everytime
********************************************************************************************/
int evolve(){
       double Gen[GSIZE];
       double Pop[PSIZE][GSIZE];  //contains the individuals of the population
       double popFitness[PSIZE];  //contains the fitness of each individual
       int popRank[PSIZE];        //contains the rank of each individual according to their fitness
       double FitnessA,FitnessB,FitTotal=0,FitMax=0;
       double GenA[GSIZE];
       double GenBias[GSIZE];
       double temp,max,fit,total;
       double mutator;
       int i,j,k,a,b,ind,winner,loser,gen=0;
       double oldFit,newFit;
       FILE *fp1;

       float randno = ran1(&idum);

       fp1 = fopen("dowryFitN3.dat","w");

       // generate random population
       for (i=0;i<PSIZE;i++)
              for (j=0; j<GSIZE;j++)
                      Pop[i][j]=ran1(&idum);

           for(i=0;i<PSIZE;i++)
           {
                   for(j=0;j<GSIZE;j++)
                           GenA[j]=Pop[i][j];
                   popFitness[i] = evaluate(GenA,0);
           }

           fillRank(popFitness,popRank);

       // evolution loop
       for (i=0;i<(GENS*PSIZE)+1;i++)
       {
                   a = selectParent(popRank);
                   do {b = selectParent(popRank);} while(a==b);

              // perform tournament
          for (j=0;j<GSIZE;j++){
                 GenA[j]=Pop[a][j];
                 GenBias[j]=Pop[b][j];
           }

                  FitnessA = popFitness[a];
                  FitnessB = popFitness[b];

              if (FitnessA>FitnessB){
                  winner=a;
                  loser=b;
                  FitTotal+=FitnessA;
                  oldFit = FitnessB;
                  if (FitnessA>FitMax)
                  	FitMax=FitnessA;
              }
              else {
                  winner=b;
                  loser=a;
                  oldFit = FitnessA;
                  FitTotal+=FitnessB;
                  if (FitnessB>FitMax)
                  	FitMax=FitnessB;
              }

              // perform transfusion and mutation on reals with a Gaussian vector mutation
              for (j=0;j<GSIZE;j++){
                      if (ran1(&idum)<RECPROB)
                      	Pop[loser][j]=Pop[winner][j];         //recombine
                        if(ran1(&idum) <= MUTPROB) // MAKE SURE THIS COMPARISON WORKS PROPERLY
                        {
                        	mutator = ran1(&idum)*2*MUTRANGE-MUTRANGE;
                            Pop[loser][j]=Pop[loser][j] + mutator;         //mutate
                            Pop[loser][j]=Pop[loser][j]>1?1-(Pop[loser][j]-1):Pop[loser][j]; //make sure new value stays between 0 and 1
                            Pop[loser][j]=Pop[loser][j]<0?fabs(Pop[loser][j]):Pop[loser][j];
                        }
              }
              newFit = evaluate(*(Pop+loser),0);
              popFitness[loser] = newFit;
              if(oldFit != newFit)
                updPopRank(popFitness,popRank,oldFit,newFit,loser);

              // every generation write statistics to file (for plotting later)
              if ((i+1)%PSIZE==0){
                      fprintf(fp1,"%f\t%f\n",FitMax,FitTotal/PSIZE);
                      printf("Generation %d completed\n",++gen);
                      printf("%f\t%f\n",FitMax,FitTotal/PSIZE);
                      FitTotal=0;
                      FitMax=0;
              }
       }

       // get best individual in the population

       FitMax=0;
       ind=0;
       for (i=0;i<PSIZE;i++){
           fit = popFitness[i];
           if (fit>FitMax){
               FitMax=fit;
               ind = i;
           }
       }

       printf("Max fitness of the final generation = %f\n",FitMax);
       for (j=0;j<GSIZE;j++)
           GenA[j]=Pop[ind][j];

       // show example and tests runs with the best evolved individual (for plotting later)
       fit=evaluate(GenA,2);
       fit=evaluate(GenA,1);

       fclose(fp1);
       return(0);
}

/********************************************************************************************
* Updates the poprank array as fitness values of the individuals change.
********************************************************************************************/
void updPopRank(double popFitness[PSIZE], int popRank[PSIZE], double oldFit, double newFit, int pos)
{
	int CandRank, insRank, currRank;
	int slideup=0, slidedown=0;
	double currVal;

	if(newFit>oldFit)
	{
		slideup=1;
		insRank = 100;
	}
	else
	{
		slidedown=1;
		insRank = 1;
	}

	CandRank = popRank[pos];

	for (int j=0; j<PSIZE; j++)
	{
		if(j == pos)
			continue;
		currVal = popFitness[j];
		currRank = popRank[j];
		if(slideup)
		{
			if(currVal >= oldFit && currVal <= newFit && currRank<CandRank)
			{
				popRank[j] = popRank[j] + 1;
				if(currRank <= insRank)
					popRank[pos] = insRank = currRank;
			}
		}
		else
		{
			if(currVal <= oldFit && currVal >= newFit && currRank>CandRank)
			{
				popRank[j] = popRank[j] - 1;
				if(currRank >= insRank)
					popRank[pos] = insRank = currRank;
			}
		}
	}
}

/********************************************************************************************
* Populates the poprank array when the individuals are evaluated for the first time.
* Then onwards, as the fitness values get updated, the updpoprank function is called.
********************************************************************************************/
void fillRank(double popFitness[PSIZE], int popRank[PSIZE])
{
	int i,j,currhipos, currhirank=0,seen[PSIZE];
	double currhi=0.0,lasthi=10.0;
	for(i=0;i<PSIZE;i++)
		seen[i]=0;
	for(i=0;i<PSIZE;i++)
	{
		for(j=0;j<PSIZE;j++)
			if(popFitness[j]>currhi && popFitness[j]<=lasthi && !seen[j])
			{
				currhi = popFitness[j];
				currhipos = j;
			}
		popRank[currhipos] = ++currhirank;
		seen[currhipos]=1;
		lasthi = currhi;
		currhi = 0;
	}
}

/********************************************************************************************
* Selects a parent for the tournament from the few top ranked individuals. The elite cut-off
* is used as a filter.
********************************************************************************************/
int selectParent(int popRank[PSIZE])
{
	int eliteNum,i,pos=0;
	eliteNum = (int) (ran1(&idum)*ELITECUTOFF);
	for(i=0;i<PSIZE;i++)
		if(eliteNum == popRank[i])
		{
			pos = i;
			break;
		}
	return pos;
}

/************************************************************************
* Receives genome, does genotype-phenotype mapping and
* depending on the case does either the regular fitness
* evaluation which consists of 5 trials OR
* does the generalization test which runs 200 trials
*************************************************************************/
double evaluate(double Gen[], int print){
	//printf("starting fitness calc..\n");
    double f,temp,vel,startPos;
       int i,j,k;
       static double Tau[NN];
       static double weight[NN][NN];
       static double Bias[NN];
       static double gain;

       // genotype to phenotype mapping
       k=0;
       for   (i=0; i<NN; i++){
              for   (j=0; j<NN;      j++){
                      weight[i][j]=Gen[k++]*2*RANGE-RANGE;
                      if (print==1) printf("weight %f\n",weight[i][j]);
              }
       }
       for   (i=0;i<NN;i++){
              Tau[i] = pow(10,(Gen[k++]*TAURANGE)-1);
              if (print==1) printf("t %f\n",Tau[i]);
       }
       for   (i=0;i<NN;i++){
              Bias[i]=Gen[k++]*2*BIASRANGE-BIASRANGE;
              if (print==1) printf("b %f\n",Bias[i]);
       }

       gain = Gen[k++]*(GAINRANGE-1)+1;
		if (print==1) printf("Gen %f\n",gain);

	   f = simulate(Tau,weight,Bias,gain);

       // generalization tests
       if(print == 2){
              f=0.0;
              for (i=0;i<200;i++){
	              f += simulate(Tau,weight,Bias,gain);
              }
              f=f/200;
              printf("Generalisation Fitness = %f\n",f);
       }

       return(f);
}


/************************************************************************
* Run the CTRNN equations through euler integration.
* First resets the network, then between presentation of items clears it.
************************************************************************/
double simulate(double Tau[NN], double weight[NN][NN], double Bias[NN], double gain){
       double f=0.0;
       double eI[NN];
	   double Gen[NN];
       double V[NN];
       double SIGM[NN];
       int   i,j,k,clearTime,itemPos,trialValue;
       double temp;
	   int nthtrial, itemChosen;
	   int **trialSet;
	   trialSet = new int*[NUMTRIALS];

	   static int relRank[NUMTRIALS][TRIALLENGTH];

	   //random generation of trials
	   genTrials(trialSet,relRank);

	   for (nthtrial=0; nthtrial < NUMTRIALS; nthtrial++)
	   {
		   itemChosen = 0;
		   //reset the network before a trial starts
		   for (i=0; i<NN; i++)
		   {
			   V[i] = 0;
			   eI[i] = 0;
			   Gen[i] = 1;
		   }

		   //clear the network before presenting an item
		   for (itemPos=0; itemPos<TRIALLENGTH; itemPos++)
		   {

			   eI[0] = 0;
			   Gen[0] = gain;

			   for (clearTime=0; clearTime<CLEARSTEPS; clearTime++)
			   {
					  for   (j=0;j<NN;j++){
							  temp=(V[j]+Bias[j]);
							  if ((int)temp<=-70) SIGM[j]=SIGMOID[0];
							  else if ((int)temp>=70) SIGM[j]=SIGMOID[19999];
							  else SIGM[j]=SIGMOID[(int)(temp*142.86)+10000];
					  }

					  // update the nodes in the CTRNN
					  for   (j=0;j<NN;j++){
							  temp=0;
							  for   (k=0;k<NN;k++)
									 temp +=     weight[k][j]*SIGM[k];
							  V[j]=V[j]+TS*((1/Tau[j])*(-V[j]+temp+(Gen[j]*eI[j])));
					  }
			   }

			   trialValue = trialSet[nthtrial][itemPos];

  			   eI[0] = 1;
			   Gen[0] = gain;

			   for (i=0;i < (int)(trialValue/TS) ;i++)
			   {
					  // calculate sigmoided outputs of the nodes
					  for   (j=0;j<NN;j++){
							  temp=(V[j]+Bias[j]);
							  if ((int)temp<=-70) SIGM[j]=SIGMOID[0];
							  else if ((int)temp>=70) SIGM[j]=SIGMOID[19999];
							  else SIGM[j]=SIGMOID[(int)(temp*142.86)+10000];
					  }

					  // update the nodes in the CTRNN
					  for   (j=0;j<NN;j++){
							  temp=0;
							  for   (k=0;k<NN;k++)
									 temp +=     weight[k][j]*SIGM[k];
							  V[j]=V[j]+TS*((1/Tau[j])*(-V[j]+temp+(Gen[j]*eI[j])));
					  }

			   }

			   //choose the item, it the activation level crosses 0.5 at the end of presentation of the item
			   if(V[NN-1] > 0.5)
			   {
				   itemChosen=1;
				   f += relRank[nthtrial][itemPos];
				   break;
			   }
		   } //end of the nth trial
		   if(!itemChosen)
		   {
			   f += relRank[nthtrial][itemPos-1];
		   }
	   }

	   //free the trialSet array
	   for(i=0;i<NUMTRIALS;i++)
	   		delete [] *(trialSet+i);

       double finalfit = f/(TRIALLENGTH * NUMTRIALS);
       return(finalfit);
}

/************************************************************************
* Updates the ranks of the items generated by the gentrials method.
************************************************************************/
void updRelRank(int *trial, int relRank[NUMTRIALS][TRIALLENGTH], int seq, int itemPos)
{
        if(itemPos==0)
        {
          relRank[seq][itemPos] = 1;
          return;
        }
	int Candidate, adjRank=0, currVal, currRank;
	Candidate = trial[itemPos];
	for (int j=0; j<=(itemPos-1); j++)
	{
		currVal = trial[j];
		currRank = relRank[seq][j];
		if((currVal < Candidate) && (currRank > adjRank))
		  adjRank = currRank;
                else if(currVal > Candidate)
	          relRank[seq][j] = relRank[seq][j] + 1;
		if(j == (itemPos-1))
			relRank[seq][j+1] = adjRank+1;
	}
}

/************************************************************************
* Generates trials randomly and retains in an array.
************************************************************************/
void genTrials(int **trialSet, int relRank[NUMTRIALS][TRIALLENGTH])
{
       int seq,value,index,randnum,num,newseq;
	   static int mark[SEQRANGE];

	   for(seq=1;seq <= NUMTRIALS;seq++)
	   {
		   memcpy(mark,mark_template,sizeof(mark));
		   newseq = seq>60?(seq+400):seq;
		   trialSet[seq-1] = new int[TRIALLENGTH];
		   for(index=0;index < TRIALLENGTH;index++)
		   {
			   do{
				   randnum = (int)(ran1(&idum)*29);
			   } while(mark[randnum]==1);
			   value = randnum + newseq;
			   mark[randnum]=1;
			   trialSet[seq-1][index] = value;
			   updRelRank(*(trialSet+seq-1),relRank,seq-1,index);
		   }
	   }
}


/************************************************************************
* random number generator from
* Random Number Generators from Numerical Recipes in C
* v2.0 (C) Copr. 1986-92 Numerical Recipes Software
************************************************************************/
float ran1(long *idum){
       int j;
       long k;
       static long iy=0;
       static long iv[NTAB];
       float temp;

       if (*idum <= 0 || !iy) {
              if (-(*idum) < 1) *idum = 1;
              else *idum = -(*idum);
              for (j=NTAB+7; j>=0; j--) {
                      k = (*idum)/IQ;
                      *idum=IA*(*idum-k*IQ)-IR*k;
                      if (*idum <0) *idum += IM;
                      if (j < NTAB) iv[j] = *idum;
              }
              iy = iv[0];
       }
       k = (*idum)/IQ;
       *idum=IA*(*idum-k*IQ)-IR*k;
       if (*idum < 0) *idum += IM;
       j = iy/NDIV;
       iy=iv[j];
       iv[j] = *idum;
       if ((temp=AM*iy) > RNMX) return RNMX;
       else return temp;
}
