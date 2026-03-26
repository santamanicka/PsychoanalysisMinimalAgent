#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include<math.h>
#include<float.h>
#include<limits.h>
#include<time.h>

#define PSIZE 50
#define Lc 1
#define GENS 200
#define DEMEWIDTH 5
#define RANGE 30
#define TRIALLENGTH 20
#define GSIZE TRIALLENGTH
#define SKIP (RANGE-TRIALLENGTH)
#define MUTRANGE 1
#define RECPROB        0.05                 // prob of recombination
#define MUTPROB 	   0.1
#define TS               0.2
#define NN          4                     // number of neurons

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

#define CLEARTS 2
#define CLEARSTEPS (int)(CLEARTS/TS)

void updPopRank(int trial[TRIALLENGTH], int popRank[TRIALLENGTH], int oldVal, int newVal, int pos);
void fillRelRank(int *trial, int relRank[PSIZE][TRIALLENGTH], int seq, int itemPos);
void genTrials(int pop[PSIZE][TRIALLENGTH], int skipmark[PSIZE][RANGE], int relRank[PSIZE][TRIALLENGTH]);
int fitness(int G[], int relRank[TRIALLENGTH], int print);
int runSim(int relRank[TRIALLENGTH], int trial[GSIZE], double T[NN], double W[NN][NN], double B[NN], double gain, FILE *fp, int print);
float ran1(long *idum);

double SIGMOID[20000];
long idum;

int main()
{
	static int Pop[PSIZE][TRIALLENGTH];
	int a,b,i,j;
	static int Ga[GSIZE], Gb[GSIZE];
	static int skipmark[PSIZE][RANGE];
	static int popFitness[PSIZE];
	static int relRank[PSIZE][TRIALLENGTH];
    double temp,max,total;
    int mutator;
    int k,ind,w,l,gen=0,hold,swap,fit,m;
    int oldVal=0,newVal=0,FitA,FitB,FitTotal=0,FitMax,newFit;
    FILE *fp;

    fp=fopen("evolprob1.dat","w");

    idum=-time(0);

    for(i=0;i<PSIZE;i++)
    	for(j=0;j<RANGE;j++)
    		skipmark[i][j]=1;

	for (i=0;i<20000;i++)
	    SIGMOID[i]=1/(1+exp(-((double)(i-10000)/142.86)));

	//printf("generating trials..\n");
	genTrials(Pop,skipmark,relRank);
	/*
	for(i=0;i<PSIZE;i++)
	{
		for(j=0;j<TRIALLENGTH;j++)
			printf("%d ",Pop[i][j]);
		printf("\n");
		for(j=0;j<TRIALLENGTH;j++)
			printf("%d ",relRank[i][j]);
		printf("\n\n");
	}
	*/

	//fillSkip(skipped,skipmark);
	//printf("finished gen trials..\n");

	for(i=0;i<PSIZE;i++)
    {
		for(j=0;j<GSIZE;j++)
			Ga[j]=Pop[i][j];
        popFitness[i] = fitness(Ga,*(relRank+i),0);
        //printf("fitness = %d\n",popFitness[i]);
    }
    //printf("calc fitness finished\n");

	for (i=0;i<(GENS*PSIZE)+1;i++)
	{
		a=((int)(PSIZE*ran1(&idum))) % PSIZE;
        //do {b=(int)(PSIZE*ran1(&idum)) % PSIZE;} while (a==b);
        b=(a + 1 + (int)(DEMEWIDTH*ran1(&idum)))%PSIZE;

		for (j=0;j<GSIZE;j++){
			Ga[j]=Pop[a][j];
            Gb[j]=Pop[b][j];
        }

        FitA = popFitness[a];
        FitB = popFitness[b];
        //printf("fitness = %d, %d\n",FitA,FitB);

		if (FitA<FitB){
                  w=a;
                  l=b;
                  FitTotal+=FitA;
                  if (FitA>FitMax) FitMax=FitA;
        }
        else {
                  w=b;
                  l=a;
                  FitTotal+=FitB;
                  if (FitB>FitMax) FitMax=FitB;
        }

		/*
		printf("before recombi and mutation..\n");
		for(j=0;j<TRIALLENGTH;j++)
					printf("%d ",Pop[l][j]);
				printf("\n");
				for(j=0;j<TRIALLENGTH;j++)
					printf("%d ",relRank[l][j]);
		printf("\n\n");
		*/

		for (j=0;j<GSIZE;j++)
		{
			if (ran1(&idum)<RECPROB)
			{
				hold = Pop[w][j];
				//printf("hold = %d\n",hold);
				if(skipmark[l][hold-1] == 1)
				{
					swap = Pop[l][j];
					Pop[l][j]=Pop[w][j];         //recombine
					skipmark[l][swap-1]=1;
					skipmark[l][hold-1]=0;
					oldVal=swap;
					newVal=hold;
					if(oldVal!=newVal)
						updPopRank(*(Pop+l), *(relRank+l), oldVal, newVal, j);
					/*
					printf("After recombination..\n");
					for(m=0;m<TRIALLENGTH;m++)
						printf("%d ",Pop[l][m]);
					printf("\n");
					for(m=0;m<TRIALLENGTH;m++)
						printf("%d ",relRank[l][m]);
					printf("\n\n");
					*/
				}
			}

            if(ran1(&idum) <= MUTPROB) // MAKE SURE THIS COMPARISON WORKS PROPERLY
            {
				mutator = (int) (ran1(&idum)*2*MUTRANGE-MUTRANGE);
                hold = Pop[l][j] + mutator;         //mutate
                //printf("hold = %d\n",hold);
                hold = hold>RANGE ? RANGE-(hold-RANGE):hold;
                hold = hold<Lc ? Lc+(Lc-hold):hold;
                if(skipmark[l][hold-1] == 1)
				{
					swap = Pop[l][j];
					Pop[l][j] = hold;
					skipmark[l][swap-1]=1;
					skipmark[l][hold-1]=0;
					oldVal=swap;
					newVal=hold;
					if(oldVal!=newVal)
						updPopRank(*(Pop+l), *(relRank+l), oldVal, newVal, j);
					/*
					printf("After mutation..\n");
					for(m=0;m<TRIALLENGTH;m++)
						printf("%d ",Pop[l][m]);
					printf("\n");
					for(m=0;m<TRIALLENGTH;m++)
						printf("%d ",relRank[l][m]);
					printf("\n\n");
					*/
				}
            }
        }

        /*
        for(k=0;k<PSIZE;k++)
		{
			for(l=0;l<TRIALLENGTH;l++)
				printf("%d ",Pop[k][l]);
			printf("\n");
			for(l=0;l<TRIALLENGTH;l++)
				printf("%d ",relRank[k][l]);
			printf("\n\n");
		}
		*/

		// Loser code!! :-)
		newFit = fitness(*(Pop+l),*(relRank+l),0);
        popFitness[l] = newFit;

        if ((i+1)%PSIZE==0)
        {
	        fprintf(fp,"%d\t%f\n",FitMax,(float)FitTotal/PSIZE);
            printf("Generation %d completed\n",++gen);
            FitTotal=0;
            FitMax=0;
        }
	}

		       // get best individual in the population

       FitMax=0;
       ind=0;
       for (i=0;i<PSIZE;i++)
       {
	      fit = popFitness[i];
	      for(j=0;j<TRIALLENGTH;j++)
	      	printf("%d ",relRank[i][j]);
	      printf("= %d\n",popFitness[i]);
          if (fit>FitMax)
          {
		     FitMax=fit;
             ind = i;
          }
       }

	   printf("Max fitness of the final generation = %d\n",FitMax);
       for (j=0;j<GSIZE;j++)
		printf("%d ",Ga[j]=Pop[ind][j]);
	   printf("\n");

       // show example and tests runs with the best evolved individual (for plotting later)
       //fit=fitness(Ga,2);
       //fit=fitness(Ga,1);

       fclose(fp);
       return(0);
}

void updPopRank(int trial[TRIALLENGTH], int popRank[TRIALLENGTH], int oldVal, int newVal, int pos)
{
	int CandRank, insRank, currRank;
	int slideup=0, slidedown=0;
	int currVal;

	if(newVal<oldVal)
	{
		slideup=1;
		insRank = 100;
	}
	else
	{
		slidedown=1;
		insRank = 0;
	}

	CandRank = popRank[pos];

	for (int j=0; j<TRIALLENGTH; j++)
	{
		if(j == pos)
			continue;
		currVal = trial[j];
		currRank = popRank[j];
		if(slideup)
		{
			if(currVal < oldVal && currVal > newVal)
			{
				popRank[j] = popRank[j] + 1;
				if(currRank < insRank)
					popRank[pos] = insRank = currRank;
			}
		}
		else
		{
			if(currVal > oldVal && currVal < newVal)
			{
				popRank[j] = popRank[j] - 1;
				if(currRank > insRank)
					popRank[pos] = insRank = currRank;
			}
		}
	}
}

void fillRelRank(int *trial, int relRank[PSIZE][TRIALLENGTH], int seq, int itemPos)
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

void genTrials(int pop[PSIZE][TRIALLENGTH], int skipmark[PSIZE][RANGE], int relRank[PSIZE][TRIALLENGTH])
{
       int seq,value,index,randnum,num;
	   int mark_template[RANGE]={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};
	   int mark[RANGE];

	   for(seq=1;seq <= PSIZE;seq++)
	   {
		   memcpy(mark,mark_template,sizeof(mark));
		   for(index=0;index < TRIALLENGTH;index++)
		   {
			   do{
				   randnum = (int)(ran1(&idum)*(RANGE-1));
			   } while(mark[randnum]==1);
			   value = randnum + Lc;
			   mark[randnum]=1;
			   pop[seq-1][index] = value;
			   skipmark[seq-1][value-1] = 0;
			   fillRelRank(*(pop+seq-1),relRank,seq-1,index);
		   }
	   }
}

/*
void fillSkip(int skipped[PSIZE][SKIP],int skipmark[PSIZE][RANGE])
{
	int skipind=0;
	for(int i=0;i<PSIZE;i++)
	{
		for(int j=0;j<RANGE;j++)
			if(skipmark[i][j] == 1)
				skipped[i][skipind++]=(j+1);
		skipind = 0;
	}
}
*/

int fitness(int G[], int relRank[TRIALLENGTH], int print)
{
	   //idum = -time(0);
	   static double temp;
       int i,f;
       static double T[NN];
       static double W[NN][NN];
       static double B[NN];
       static double gain;
       FILE *fp;
       fp = fopen("dowanals1.dat","w");


// Below, so far the best n/w evolved with a change in tau range - decreased lower bound to 0.1 from 1.
// This one gives a generalisation fitness of 0.74 with 0.81 as the best.


	   	   W[0][0] = -2.129930;
	   	   W[1][0] = -1.329751;
	   	   W[2][0] = -2.419412;
	   	   W[3][0] = -4.956219;
	   	   W[0][1] =  -3.193650;
	   	   W[1][1] = 4.334248;
	   	   W[2][1] = 2.960982;
	   	   W[3][1] = -0.875818;
	   	   W[0][2] = -4.038367;
	   	   W[1][2] = -2.926741;
	   	   W[2][2] = 4.340706;
	   	   W[3][2] = 0.771774;
	   	   W[0][3] = 1.680431;
	   	   W[1][3] = -4.623019;
	   	   W[2][3] = -0.527769;
	   	   W[3][3] = 1.693080;

	   	   T[0] = 0.859910;
	   	   T[1] = 0.429395;
	   	   T[2] = 137.445790;
	   	   T[3] = 31.610470;

	   	   B[0] = -1.363478;
	   	   B[1] = -1.721527;
	   	   B[2] = -0.777277;
	   	   B[3] = 1.032242;

	   	   gain = 5.806828;

	   f = runSim(relRank,G,T,W,B,gain,fp,print);

	   /*
	   f=0.0;


             for (i=0;i<5000;i++){
				  fprintf(fp,"\n\nRun %d\n",i+1);
	              f += runSim(T,W,B,gain,fp,0);
	              printf("Simualtion %d over\n",i);
              }
              f=f/5000;
              printf("Generalisation Fitness = %f\n",f);
        */


		fclose(fp);

       return(f);
}


/************************************************************************
* name:                   runSim
* description:  performs Euler integration to the N-dimensional
*                           dynamical system which describes the agent/environment
************************************************************************/
int runSim(int relRank[TRIALLENGTH], int trial[GSIZE], double T[NN], double W[NN][NN], double B[NN], double gain, FILE *fp, int print)
{
        //printf("starting simulation...\n");
       int f=0;
       static double eI[NN];
       static double g[NN];
       static double V[NN];
       static double SIGM[NN];
       int   i,j,k,clearTime,itemPos,trialValue;
       double temp,tempPos = 0.0;
       int itemChosen;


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
                                              //temp=(V[j]+B[j])*-g[j];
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

                                              //V[j]=V[j]+TS*((1/T[j])*(-V[j]+temp+eI[j]));
											  V[j]=V[j]+TS*((1/T[j])*(-V[j]+temp+(g[j]*eI[j])));
                              }
               }

               trialValue = trial[itemPos];

               fprintf(fp,"%d ",trialValue);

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
                                              //temp=(V[j]+B[j])*-g[j];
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

                                              //V[j]=V[j]+TS*((1/T[j])*(-V[j]+temp+eI[j]));
											  V[j]=V[j]+TS*((1/T[j])*(-V[j]+temp+(g[j]*eI[j])));
											  //temp=(V[j]+B[j])*-1;
                                              //SIGM[j] = 1/(1+exp(temp));
                              }


							  /*
							  for(int l=0;l<NN;l++)
								fprintf(fp,"%f\t",SIGM[l]);
                              fprintf(fp,"%f\t%f\t%f\t%f\t%d\t%d\n",V[0],V[1],V[2],V[NN-1],trialValue,relRank[nthtrial][itemPos]);
                              */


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
                                  fprintf(fp,"%f\t%f\t%f\n",V[NN-1],trialValue,relRank[itemPos]);

                              }
               }

               if(itemChosen)
               {
                       f = relRank[itemPos];
					   //tempPos += itemPos;
					   //fprintf(fp,";Rank = %d, Pos = %d\n",relRank[nthtrial][itemPos],(itemPos));
                       //printf("Item selected, value = %d, relRank = %d, itemPos = %d\n", trialValue, relRank[nthtrial][itemPos],itemPos);
                       break;
               }
       } //end of the nth trial
       if(!itemChosen)
       {
               f = relRank[itemPos-1];
			   //tempPos += (itemPos-1);
			   //fprintf(fp,";Rank = %d, Pos = %d\n",relRank[nthtrial][itemPos-1],(itemPos-1));
               //printf("Last item chosen, value = %d, relRank = %d, itemPos = %d\n", trialValue, relRank[nthtrial][itemPos-1],itemPos-1);
       }
       //printf("Avg position in this trial = %f\n",(tempPos/(nthtrial+1)));

       //double finalfit = f/(TRIALLENGTH * PSIZE);
       //printf("Fitness = %f\n",finalfit);
       return(f);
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