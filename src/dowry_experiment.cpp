// gain factor is multiplied with the external inout here.//
// fitness of a n/w is measured in eery iteration //
// rank-based selection with 50% elitism is used //
// 100 individuals with 30000 gens //
// mutprob=0.3 and mutrange=0.3, changed from 0.2 each//

/********************************************************************************************
//Example Code for the GA+CTRNN exercise, written in C by Eduardo
//NOTE_1: It includes a fancy pseudo-random number generator at the end,
//but for most practical purposes your normal in-built PRN generator will be good enough.
//NOTE_2: This is just *one* way of doing it, plenty of other ways possible. But this way works,
//so if your own way didn't, maybe you can pick up an idea or two from here!
/********************************************************************************************/

#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include<math.h>
#include<float.h>
#include<limits.h>
#include<time.h>

 //---------------- evolution parameters
#define GENS            10000               // number of generations
#define GAUSVECMUT    0.02                // Gaussian vector mutation -- NOT NEEDED, ORIGINALLY 0.01
#define PSIZE           80                   // population size
#define RECPROB        0.3                 // prob of recombination
#define MUTPROB 	   0.3
#define DEMEWIDTH     20                    // deme size


//---------------- fitness evaluation parameters
#define TRIAL           50                   // units of time for each trial -- NOT NEEDED, AS THE SIZE OF EACH TRIAL DEPENDS ON THE VALUE PRESENTED
#define EVAL            30                   // time at which the agent starts being evaluated -- NOT NEEDED, AS THE EVAL IS DONE AS SOON AS A VALUE IS SELECTED
#define REPEAT         100                 // number of trials per fitness evaluation -- MAY BE NEEDED
#define VELRANGE      2                    // range of different possible velocities [0,2] -- NOT NEEDED
#define STARTPOSRANGE 100               // range of different starting positions [0,100] -- NOT NEEDED
#define MUTRANGE	  0.3
#define TAURANGE	  3.8
#define BIASRANGE	  2
#define GAINRANGE	  7

 //---------------- euler integration parameters
#define TS               0.2                 // time step of the simulation
#define TRIALTS        (int)(TRIAL/TS) // conversion to No. of timesteps -- NOT NEEDED
#define EVALTS         (int)(EVAL/TS)  // conversion to No. of timesteps -- NOT NEEDED

 //---------------- CTRNN parameters
#define NN          4                     // number of neurons
#define GSIZE       (NN*NN+2*NN+1)      // genome size
#define RANGE       5                     // range of weights [-5,5]
#define RANDINIT      1                    // random initialization of node activations [-bias-1,-bias+1] -- NOT NEEDED AS THE INIT VALUES ARE ZERO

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
#define NUMTRIALS 60
#define TRIALLENGTH 20
#define CLEARTS 2
#define CLEARSTEPS (int)(CLEARTS/TS)

#define ELITECUTOFF (int)(PSIZE/8)

 //----------------- function declarations
int main(void);
int evolve();
double fitness(double G[], int print);
double runSim(double T[NN], double W[NN][NN], double B[NN], double gain, FILE *fp, int print);
float ran1(long *idum);
float gasdev(long *idum);

void genTrials(int**,int[NUMTRIALS][TRIALLENGTH]);
void updRelRank(int*, int relRank[TRIALLENGTH], int);

void updPopRank(double popFitness[PSIZE], int popRank[PSIZE], double oldFit, double newFit, int pos);
void fillRank(double popFitness[PSIZE], int popRank[PSIZE]);
int selectParent(int popRank[PSIZE]);
void printArr(int popRank[PSIZE]);

double SIGMOID[20000];                           //look-up table for sigmoid function
long idum;                                            //seed for random number generator

 /********************************************************************************************
* name:                   main
* description:  main procedure,
*                           creates a sigmoid table (saves a lot of time!!)
*                           and then evolves an agent
*             compile:   gcc main.c –lm –O3 -o main
*      as a result it will generate three files
*      ctrnn.dat with the activations of the best evolved CTRNN for one fitness eval
*      evol.dat with the best and average fitness per generation
*      gen.dat     with the velocity and fitness of the best evolved CTRNN for that velocity
********************************************************************************************/

int main(void){
       int i;
       idum=-time(0);

       for (i=0;i<20000;i++)
            SIGMOID[i]=1/(1+exp(-((double)(i-10000)/142.86)));

        evolve();
	return 0;
}

/********************************************************************************************
* name:            evolve
* description:  performs Inman's microbial algorithm with fitness evaluations everytime
********************************************************************************************/
int evolve(){
       double G[GSIZE];
       double Pop[PSIZE][GSIZE];
       double popFitness[PSIZE];
       int popRank[PSIZE];
       double FitA,FitB,FitTotal=0,FitMax=0;
       double Ga[GSIZE];
       double Gb[GSIZE];
       double temp,max,fit,total;
       double mutator;
       int i,j,k,a,b,ind,w,l,gen=0;
       double oldFit,newFit;
       FILE *fp1;

       float randno = ran1(&idum);

       fp1 = fopen("evoldowexp4.dat","w");

       // generate random population
       for (i=0;i<PSIZE;i++)
              for (j=0; j<GSIZE;j++)
                      Pop[i][j]=ran1(&idum); //PREVIOUSLY, THE ARRAY WAS STORED AS IN COLUMN-MAJOR ORDERING, WHEREAS ROW-MAJOR STORAGE IS FASTER.

           /*for (i=0;i<PSIZE;i++)
           {
                   popFitness[i] = 0;
                   popRank[i] = 1;
           }*/

           for(i=0;i<PSIZE;i++)
           {
                   for(j=0;j<GSIZE;j++)
                           Ga[j]=Pop[i][j];
                   popFitness[i] = fitness(Ga,0);
           }

           fillRank(popFitness,popRank);

       // evolution loop
       for (i=0;i<(GENS*PSIZE)+1;i++)
       {
                   /*
                   for(i=0;i<PSIZE;i++)
                     printf("%f ",popFitness[i]);
                   printf("\n");
                   printArr(popRank);

                   printf("parent selection started..\n");
                   */

                   a = selectParent(popRank);
                   do {b = selectParent(popRank);} while(a==b);
                   //printf("parent selection ended..\n");
                   //printf("iteration = %d\n",i);
              // choose two different individuals from the population
              //a=((int)(PSIZE*ran1(&idum))) % PSIZE; //PREVIOUSLY, THERE WAS NO MODULUS. THAT MEANS IF RAN1 RETURNED 1, THEN a=PSIZE WHICH EXCEEDS THE Pop
              //do {b=(int)(PSIZE*ran1(&idum)) % PSIZE;} while (a==b);
              //b=(a + 1 + (int)(DEMEWIDTH*ran1(&idum)))%PSIZE;

              // perform tournament
          for (j=0;j<GSIZE;j++){
                  Ga[j]=Pop[a][j];
                 Gb[j]=Pop[b][j];
           }
              //FitA=fitness(Ga,0);
              //FitB=fitness(Gb,0);

                  FitA = popFitness[a];
                  FitB = popFitness[b];

              if (FitA>FitB){
                  w=a;
                  l=b;
                  FitTotal+=FitA;
                                  oldFit = FitB;
                  if (FitA>FitMax) FitMax=FitA;
              }
              else {
                  w=b;
                  l=a;
                                  oldFit = FitA;
                  FitTotal+=FitB;
                  if (FitB>FitMax) FitMax=FitB;
              }

              // perform transfusion and mutation on reals with a Gaussian vector mutation
                          //printf("Starting recom and mutation...\n");
              for (j=0;j<GSIZE;j++){
                      if (ran1(&idum)<RECPROB) Pop[l][j]=Pop[w][j];         //recombine
                      //Pop[j][l]=Pop[j][l]+gasdev(&idum)*GAUSVECMUT;         //mutate
                                          if(ran1(&idum) <= MUTPROB) // MAKE SURE THIS COMPARISON WORKS PROPERLY
                                          {
                                            mutator = ran1(&idum)*2*MUTRANGE-MUTRANGE;
                                        //        Pop[j][l]=Pop[j][l]+gasdev(&idum)*GAUSVECMUT;         //mutate
                                                  /*randno = randno + gasdev(&idum)*GAUSVECMUT;
                                                  randno=randno>1?1-(randno-1):randno;     //make sure new value stays between 0 and 1
                                          randno=randno<0?fabs(randno):randno;
                                                  printf("%f ", randno);*/
                                  Pop[l][j]=Pop[l][j] + mutator;         //mutate
                                      Pop[l][j]=Pop[l][j]>1?1-(Pop[l][j]-1):Pop[l][j];     //make sure new value stays between 0 and 1
                                          Pop[l][j]=Pop[l][j]<0?fabs(Pop[l][j]):Pop[l][j];
                                                  //printf("%f ", Pop[l][j]);

                                                  //printf("Rank update started..\n");

                                                  //printf("rank update ended..\n");
                                          }
              }
              newFit = fitness(*(Pop+l),0);
              popFitness[l] = newFit;
              if(oldFit != newFit)
                updPopRank(popFitness,popRank,oldFit,newFit,l);

              // every generation write statistics to file (for plotting later)
              if ((i+1)%PSIZE==0){
                      fprintf(fp1,"%f\t%f\n",FitMax,FitTotal/PSIZE);
                      printf("Generation %d completed\n",++gen);
                      FitTotal=0;
                      FitMax=0;
              }
       }

       // get best individual in the population

       FitMax=0;
       ind=0;
       for (i=0;i<PSIZE;i++){
      //for (j=0;j<GSIZE;j++)
        //          Ga[j]=Pop[i][j];
           //fit=fitness(Ga,0);
                   fit = popFitness[i];
           if (fit>FitMax){
               FitMax=fit;
               ind = i;
           }
       }
           printf("Max fitness of the final generation = %f\n",FitMax);
       for (j=0;j<GSIZE;j++)
           Ga[j]=Pop[ind][j];


       // show example and tests runs with the best evolved individual (for plotting later)
       fit=fitness(Ga,2);
       fit=fitness(Ga,1);

       fclose(fp1);
       return(0);
}


void printArr(int popRank[PSIZE])
{
	for(int i=0;i<PSIZE;i++)
		printf("%d ",popRank[i]);
	printf("\n");
}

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
* name:                   fitness
* description:  receives genome, does genotype-phenotype mapping and
*                           depending on the case does either the regular fitness
*                           evaluation which consists of 5 trials OR
*                           does the generalization test which runs 200 trials
*************************************************************************/
double fitness(double G[], int print){
	//printf("starting fitness calc..\n");
    double f,temp,vel,startPos;
       int i,j,k;
       static double T[NN];
       static double W[NN][NN];
       static double B[NN];
       static double gain;
       FILE *fp;

       if (print==1) fp = fopen("ctrnndowexp4.dat","w");
       if (print==2) fp = fopen("gendowexp4.dat","w");

       // genotype to phenotype mapping
       k=0;
       for   (i=0; i<NN; i++){
              for   (j=0; j<NN;      j++){
                      W[i][j]=G[k++]*2*RANGE-RANGE;
                      if (print==1) printf("w %f\n",W[i][j]);
              }
       }
       for   (i=0;i<NN;i++){
              //T[i]=exp(G[k++]*4);
              //T[i] = pow(G[k++]*TAURANGE,10);
              T[i] = pow(10,(G[k++]*TAURANGE)-1);
              if (print==1) printf("t %f\n",T[i]);
       }
       for   (i=0;i<NN;i++){
              B[i]=G[k++]*2*BIASRANGE-BIASRANGE;
              if (print==1) printf("b %f\n",B[i]);
       }

       gain = G[k++]*(GAINRANGE-1)+1;
		if (print==1) printf("g %f\n",gain);

	   f = runSim(T,W,B,gain,fp,print);


       // regular fitness evaluation
       /*if (print<2){
              f=0.0;
              for (i=0;i<REPEAT;i++){
                      vel=ran1(&idum)*VELRANGE;
                      startPos=ran1(&idum)*STARTPOSRANGE;
                      f += runSim(startPos,vel,T,W,B,fp,print);
              }
              f=f/REPEAT;
       }*/
       // generalization tests
       if(print == 2){
              f=0.0;
              for (i=0;i<200;i++){
	              f += runSim(T,W,B,gain,fp,0);
              }
              f=f/200;
              printf("Generalisation Fitness = %f\n",f);
       }

       if (print) fclose(fp);

       return(f);
}


/************************************************************************
* name:                   runSim
* description:  performs Euler integration to the N-dimensional
*                           dynamical system which describes the agent/environment
************************************************************************/
double runSim(double T[NN], double W[NN][NN], double B[NN], double gain, FILE *fp, int print){
	//printf("starting simulation...\n");
       double f=0.0;
       double eI[NN];
	   double g[NN];
       double V[NN];
       double SIGM[NN];
       int   i,j,k,clearTime,itemPos,trialValue;
       double temp;
	   int nthtrial, itemChosen;
	   int **trialSet;
	   trialSet = new int*[NUMTRIALS];

	   static int relRank[NUMTRIALS][TRIALLENGTH];

	   genTrials(trialSet,relRank);
	   //printf("trialSet created...\n");

	   for (nthtrial=0; nthtrial < NUMTRIALS; nthtrial++)
	   {
		   //printf("trial number = %d\n",nthtrial);
		   itemChosen = 0;
	       //Reset the n/w at the start of each trial
		   for (i=0; i<NN; i++)
		   {
			   V[i] = 0;
			   eI[i] = 0;
			   g[i] = 1;
		   }
		   //relRank[0] = 1;

		   for (itemPos=0; itemPos<TRIALLENGTH; itemPos++)
		   { //start of the nth trial
			   //printf("item position = %d ",itemPos);

			   eI[0] = 0;
			   g[0] = gain;

			   for (clearTime=0; clearTime<CLEARSTEPS; clearTime++)
			   {
					  for   (j=0;j<NN;j++){
							  temp=(V[j]+B[j]);
							  //SIGM[j] = 1/(1+exp(temp));
							  if ((int)temp<=-70) SIGM[j]=SIGMOID[0];
							  else if ((int)temp>=70) SIGM[j]=SIGMOID[19999];
							  else SIGM[j]=SIGMOID[(int)(temp*142.86)+10000];
					  }

					  // update the nodes in the CTRNN
					  for   (j=0;j<NN;j++){
							  temp=0;
							  for   (k=0;k<NN;k++)
									 temp +=     W[k][j]*SIGM[k];
							  V[j]=V[j]+TS*((1/T[j])*(-V[j]+temp+(g[j]*eI[j])));
					  }
			   }

			   trialValue = trialSet[nthtrial][itemPos];
			   //printf("trail value = %d, %d ",trialValue,(int)(trialValue/TS));
			   //updRelRank(*(trialSet+nthtrial),relRank,itemPos);
			   //printf("relative rank updated..\n");


			   // euler integration por LEN units of time
  			   eI[0] = 1;
			   g[0] = gain;

			   for (i=0;i < (int)(trialValue/TS) ;i++)
			   {
				   //printf("trial num = %d ",i);

					  // calculate sigmoided outputs of the nodes
					  for   (j=0;j<NN;j++){
							  temp=(V[j]+B[j]);
							  //SIGM[j] = 1/(1+exp(temp));
							  if ((int)temp<=-70) SIGM[j]=SIGMOID[0];
							  else if ((int)temp>=70) SIGM[j]=SIGMOID[19999];
							  else SIGM[j]=SIGMOID[(int)(temp*142.86)+10000];
					  }

					  // update the nodes in the CTRNN
					  for   (j=0;j<NN;j++){
							  temp=0;
							  for   (k=0;k<NN;k++)
									 temp +=     W[k][j]*SIGM[k];
							  V[j]=V[j]+TS*((1/T[j])*(-V[j]+temp+(g[j]*eI[j])));
					  }

					  if(V[NN-1] > 0.5)
					  {
						  itemChosen = 1;
						  break;    // REMEMBER - to test without the break in place
					  }
					  else
						  itemChosen = 0;


					  // target output
					  // Santa's note: output measured only from one node.
					  //if (i>EVALTS) f+=fabs(V[NN-1]-vel);

					  // output node activations
						if (print)
						{
							  for(j=0;j<NN;j++)
									 fprintf(fp,"%f\t",SIGM[j]);
							  fprintf(fp,"%f\t%d\t%d\n",V[NN-1],trialValue,relRank[nthtrial][itemPos]);
					    }
			   }

			   if(itemChosen)
			   {
				   f += relRank[nthtrial][itemPos];
				   //printf("Item selected, value = %d, relRank = %d, itemPos = %d\n", trialValue, relRank[nthtrial][itemPos],itemPos);
				   break;
			   }
		   } //end of the nth trial
		   if(!itemChosen)
		   {
			   f += relRank[nthtrial][itemPos-1];
			   //printf("Last item chosen, value = %d, relRank = %d, itemPos = %d\n", trialValue, relRank[nthtrial][itemPos-1],itemPos-1);
		   }
	   }
	   //free(trialSet)/;
	   for(i=0;i<NUMTRIALS;i++)
	   		delete [] *(trialSet+i);

	   //free(relRank);
       double finalfit = f/(TRIALLENGTH * NUMTRIALS);
       //printf("Fitness = %f\n",finalfit);
       return(finalfit);
}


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


void genTrials(int **trialSet, int relRank[NUMTRIALS][TRIALLENGTH])
{
       int seq,value,index,randnum,num;
	   static int mark_template[30]={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};
	   static int mark[30];

	   for(seq=1;seq <= NUMTRIALS;seq++)
	   {
		   memcpy(mark,mark_template,sizeof(mark));
		   trialSet[seq-1] = new int[TRIALLENGTH];
		   for(index=0;index < TRIALLENGTH;index++)
		   {
			   do{
				   randnum = (int)(ran1(&idum)*29);
			   } while(mark[randnum]==1);
			   value = randnum + seq;
			   mark[randnum]=1;
			   trialSet[seq-1][index] = value;
			   updRelRank(*(trialSet+seq-1),relRank,seq-1,index);
		   }
	   }
}


/************************************************************************
* name:                   ran1 & gasdev
* description:  random and gaussian random generators from
*                           Random Number Generators from Numerical Recipes in C
*                           v2.0 (C) Copr. 1986-92 Numerical Recipes Software
* input:          All parameters for the evolution technique and for
*                           the euler integration of the CTRNN are globally
*                           set through the #define variables.
* output:         The program writes all output to files (*.dat) for
*                           later statistical, graphical and analytical purposes.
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
float gasdev(long *idum){

       float ran1(long *idum);
       static int iset=0;
       static float gset;
       float fac,rsq,v1,v2;

       if (iset == 0) {
              do {
                      v1=2.0*ran1(idum)-1.0;
                      v2=2.0*ran1(idum)-1.0;
                      rsq=v1*v1+v2*v2;
              } while (rsq >= 1.0 || rsq==0.0);
              fac=sqrt(-2.0*log(rsq)/rsq);
              gset=v1*fac;
              iset=1;
              return v2*fac;
       } else {
              iset =0;
              return gset;
       }

}
