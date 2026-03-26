 /********************************************************************************************
Example Code for the GA+CTRNN exercise, written in C by Eduardo
NOTE_1: It includes a fancy pseudo-random number generator at the end,
but for most practical purposes your normal in-built PRN generator will be good enough.
NOTE_2: This is just *one* way of doing it, plenty of other ways possible. But this way works,
so if your own way didn't, maybe you can pick up an idea or two from here!
********************************************************************************************/

#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include<math.h>
#include<float.h>
#include<limits.h>
#include<time.h>

 //---------------- fitness evaluation parameters
#define TRIAL           50                   // units of time for each trial -- NOT NEEDED, AS THE SIZE OF EACH TRIAL DEPENDS ON THE VALUE PRESENTED
#define EVAL            30                   // time at which the agent starts being evaluated -- NOT NEEDED, AS THE EVAL IS DONE AS SOON AS A VALUE IS SELECTED
#define REPEAT         100                 // number of trials per fitness evaluation -- MAY BE NEEDED
#define VELRANGE      2                    // range of different possible velocities [0,2] -- NOT NEEDED
#define STARTPOSRANGE 100               // range of different starting positions [0,100] -- NOT NEEDED
#define MUTRANGE	  0.2
#define TAURANGE	  2.8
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

 //----------------- function declarations
int main(void);
double runSim(double T[NN], double W[NN][NN], double B[NN], double gain, FILE *fp, int print);
float ran1(long *idum);
float gasdev(long *idum);

int** genTrials(int[NUMTRIALS][TRIALLENGTH]);
void updRelRank(int*, int relRank[TRIALLENGTH], int);

//double SIGMOID[20000];                           //look-up table for sigmoid function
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

int main() {

	   idum = -time(0);

	   double f,temp;
       int i;
       double T[NN];
       double W[NN][NN];
       double B[NN];
       double gain;
       FILE *fp;
       fp = fopen("dowanals1B.dat","w");


	   /*
	   for (i=0;i<20000;i++)
	       SIGMOID[i]=1/(1+exp(-((double)(i-10000)/142.86)));
	   */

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


//The best evolved n/w so far with the original threshold logic. Mean fit=0.74, same as the other best n/w
		   /*
	   	   W[0][0] = -0.744026;
		   W[0][1] = 2.395746;
		   W[0][2] = -0.296505;
		   W[0][3] = 2.120096;
		   W[1][0] = 0.818743;
		   W[1][1] = -4.829388;
		   W[1][2] = -3.410042;
		   W[1][3] = -3.145099;
		   W[2][0] = -0.344417;
		   W[2][1] = 1.448848;
		   W[2][2] = 4.833700;
		   W[2][3] = 4.198339;
		   W[3][0] = -4.913282;
		   W[3][1] = 1.830852;
		   W[3][2] = -0.096895;
		   W[3][3] = 1.296698;
		   T[0] = 3.939339;
		   T[1] = 358.841803;
		   T[2] = 17.613176;
		   T[3] = 22.553297;
		   B[0] = -1.336118;
		   B[1] = 0.079064;
		   B[2] = -1.928700;
		   B[3] = -1.408360;
		   gain = 4.167492;
		   */


	   	   /*
	   	   W[0][0] = -3.1209;
		   	   W[1][0] = -5.0;
		   	   W[2][0] = -1.9403;
		   	   W[3][0] = 3.4296;
		   	   W[0][1] = -0.3172;
		   	   W[1][1] = 1.5386;
		   	   W[2][1] = -5.0;
		   	   W[3][1] = 3.0553;
		   	   W[0][2] = -5.0;
		   	   W[1][2] = -0.5233;
		   	   W[2][2] = 4.5881;
		   	   W[3][2] = 3.0306;
		   	   W[0][3] = 4.1196;
		   	   W[1][3] = -3.3969;
		   	   W[2][3] = -4.9464;
		   	   W[3][3] = -5.0;

		   	   T[0] = 1.0;
		   	   T[1] = 330.161170;
		   	   T[2] = 1.071498;
		   	   T[3] = 42.389673;

		   	   B[0] = -1.032616;
		   	   B[1] = 0.187748;
		   	   B[2] = 0.482778;
		   	   B[3] = -1.282664;

	   gain = 1.0;
	   */


		   //triallength=50, seqrange=60,gens=5000
		   /*
	   	   W[0][0] = 0.294614;
		   W[1][0] = -2.426752;
		   W[2][0] = 3.050408;
		   W[3][0] = -2.442851;
		   W[0][1] =  -0.282865;
		   W[1][1] = 0.762235;
		   W[2][1] = -1.162670;
		   W[3][1] = 1.229668;
		   W[0][2] = -2.161766;
		   W[1][2] = 2.530118;
		   W[2][2] = 3.333034;
		   W[3][2] = -0.894922;
		   W[0][3] = 4.483711;
		   W[1][3] = 3.902230;
		   W[2][3] = 0.273429;
		   W[3][3] = -4.875067;

		   T[0] = 1.782494;
		   T[1] = 0.370502;
		   T[2] = 499.307469;
		   T[3] = 105.605117;

		   B[0] = -1.891623;
		   B[1] = -1.164136;
		   B[2] = -1.151800;
		   B[3] = 0.270875;

		   gain = 3.562937;
		   */


		   /*
	   	   W[0][0] = -3.223163;
	   	   W[1][0] = -0.936371;
	   	   W[2][0] = 3.952895;
	   	   W[3][0] = -2.579762;
	   	   W[0][1] =  -2.500196;
	   	   W[1][1] = 2.749773;
	   	   W[2][1] = -3.798750;
	   	   W[3][1] = 2.559109;
	   	   W[0][2] = -3.943737;
	   	   W[1][2] = -3.135223;
	   	   W[2][2] = -0.723922;
	   	   W[3][2] = -3.248374;
	   	   W[0][3] = 2.725006;
	   	   W[1][3] = 4.901529;
	   	   W[2][3] = 0.645375;
	   	   W[3][3] = -4.486822;

	   	   T[0] = 1.227316;
	   	   T[1] = 95.013550;
	   	   T[2] = 6.354479;
	   	   T[3] = 59.043973;

	   	   B[0] = 0.587203;
	   	   B[1] = -1.485721;
	   	   B[2] = 1.534636;
	   	   B[3] = -0.445753;

	   	   gain = 4.220936;
	   	   */

	   //f = runSim(T,W,B,gain,fp,print);

	   f=0.0;


             for (i=0;i<200;i++){
				  fprintf(fp,"\n\nRun %d\n",i+1);
	              f += runSim(T,W,B,gain,fp,0);
	              printf("Simulation %d over\n",i);
              }
              f=f/200;
              printf("Generalisation Fitness = %f\n",f);


       //if (print)
		fclose(fp);

       //return(f);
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
       double temp,tempPos = 0.0;
           int **trialSet, nthtrial, itemChosen;
           int relRank[NUMTRIALS][TRIALLENGTH];

           trialSet = genTrials(relRank);
           //printf("trialSet created...\n");

           for (nthtrial=0; nthtrial < NUMTRIALS; nthtrial++)
		   {
					   fprintf(fp,"Trial %d\n",nthtrial+1);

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
                                                          //temp=(V[j]+B[j])*-g[j];
														  temp=(V[j]+B[j])*-1;
                                                          SIGM[j] = 1/(1+exp(temp));
                                                          /*
                                                          if ((int)temp<=-70) SIGM[j]=SIGMOID[0];
                                                          else if ((int)temp>=70) SIGM[j]=SIGMOID[19999];
                                                          else SIGM[j]=SIGMOID[(int)(temp*142.86)+10000];
                                                          */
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

                           trialValue = trialSet[nthtrial][itemPos];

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
														  temp=(V[j]+B[j])*-1;
                                                          SIGM[j] = 1/(1+exp(temp));
                                                          /*
                                                          if ((int)temp<=-70) SIGM[j]=SIGMOID[0];
                                                          else if ((int)temp>=70) SIGM[j]=SIGMOID[19999];
                                                          else SIGM[j]=SIGMOID[(int)(temp*142.86)+10000];
                                                          */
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
                                                          fprintf(fp,"%f\t%f\t%f\n",V[NN-1],trialValue,relRank[nthtrial][itemPos]);

                                            }
                           }

                           if(itemChosen)
                           {
                                   f += relRank[nthtrial][itemPos];
								   tempPos += itemPos;
								   fprintf(fp,";Rank = %d, Pos = %d\n",relRank[nthtrial][itemPos],(itemPos));
                                   //printf("Item selected, value = %d, relRank = %d, itemPos = %d\n", trialValue, relRank[nthtrial][itemPos],itemPos);
                                   break;
                           }
                   } //end of the nth trial
                   if(!itemChosen)
                   {
                           f += relRank[nthtrial][itemPos-1];
						   tempPos += (itemPos-1);
						   fprintf(fp,";Rank = %d, Pos = %d\n",relRank[nthtrial][itemPos-1],(itemPos-1));
                           //printf("Last item chosen, value = %d, relRank = %d, itemPos = %d\n", trialValue, relRank[nthtrial][itemPos-1],itemPos-1);
                   }
                   //printf("Avg position in this trial = %f\n",(tempPos/(nthtrial+1)));
           }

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


int** genTrials(int relRank[NUMTRIALS][TRIALLENGTH])
{
       int seq,value,index,randnum,num;
           int mark_template[30]={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};
           //int mark_template[20]={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};
           int mark[30];
           //int mark[20];
           int **trialset;
           trialset = new int*[NUMTRIALS];

           for(seq=1;seq <= NUMTRIALS;seq++)
           {
                   memcpy(mark,mark_template,sizeof(mark));
                   trialset[seq-1] = new int[TRIALLENGTH];
                   for(index=0;index < TRIALLENGTH;index++)
                   {
                           do{
                                   randnum = (int)(ran1(&idum)*29);
                                   //randnum = (int)(ran1(&idum)*19);
                           } while(mark[randnum]==1);
                           //value = randnum + seq;
                           value = randnum + 1;
                           mark[randnum]=1;
                           trialset[seq-1][index] = value;
                           updRelRank(*(trialset+seq-1),relRank,seq-1,index);
                   }
           }
           return trialset;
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