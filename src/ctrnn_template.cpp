 /********************************************************************************************
Example Code for the GA+CTRNN exercise, written in C by Eduardo
NOTE_1: It includes a fancy pseudo-random number generator at the end,
but for most practical purposes your normal in-built PRN generator will be good enough.
NOTE_2: This is just *one* way of doing it, plenty of other ways possible. But this way works,
so if your own way didn't, maybe you can pick up an idea or two from here!
********************************************************************************************/

#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<float.h>
#include<limits.h>
#include<time.h>

 //---------------- evolution parameters
#define GENS            100               // number of generations -- changed from 10000
#define GAUSVECMUT    0.01                // Gaussian vector mutation
#define PSIZE           20                   // population size
#define RECPROB        0.5                 // prob of recombination
#define DEMEWIDTH     5                    // deme size


//---------------- fitness evaluation parameters
#define TRIAL           50                   // units of time for each trial
#define EVAL            30                   // time at which the agent starts being evaluated
#define REPEAT         10                 // number of trials per fitness evaluation -- changed from 100
#define VELRANGE      2                    // range of different possible velocities [0,2]
#define STARTPOSRANGE 100               // range of different starting positions [0,100]

 //---------------- euler integration parameters
#define TS               0.1                 // time step of the simulation
#define TRIALTS        (int)(TRIAL/TS) // conversion to No. of timesteps
#define EVALTS         (int)(EVAL/TS)  // conversion to No. of timesteps

 //---------------- CTRNN parameters
#define NN          3                     // number of neurons
#define GSIZE       (NN*NN+2*NN)      // genome size
#define RANGE       5                     // range of weights [-5,5]
#define RANDINIT      1                    // random initialization of node activations [-bias-1,-bias+1]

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

 //----------------- function declarations
int main(void);
int evolve();
double fitness(double G[], int print);
double runSim(double start, double vel, double T[NN], double W[NN][NN], double B[NN], FILE *fp, int print);
float ran1(long *idum);
float gasdev(long *idum);

double SIGMOID[10000];                           //look-up table for sigmoid function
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

       for (i=0;i<10000;i++)
              SIGMOID[i]=1/(1+exp(-((double)(i-5000)/500)));

        evolve();
}

 /********************************************************************************************
* name:            evolve
* description:  performs Inman's microbial algorithm with fitness evaluations everytime
********************************************************************************************/
int evolve(){
       double G[GSIZE];
       double Pop[GSIZE][PSIZE];
       double FitA,FitB,FitTotal=0,FitMax=0;
       double Ga[GSIZE];
       double Gb[GSIZE];
       double temp,max,fit,total;
       int i,j,k,a,b,ind,w,l;
       FILE *fp1;

       fp1 = fopen("evolsan.dat","w");

       // generate random population
       for (i=0;i<PSIZE;i++)
              for (j=0; j<GSIZE;j++)
                      Pop[j][i]=ran1(&idum);

       // evolution loop
       for (i=0;i<(GENS*PSIZE)+1;i++)
       {
              // choose two different individuals from the population
              a=PSIZE*ran1(&idum);
              //do {b=PSIZE*ran1(&idum);} while (a==b);
              b=(a + 1 + (int)(DEMEWIDTH*ran1(&idum)))%PSIZE;

              // perform tournament
          for (j=0;j<GSIZE;j++){
                  Ga[j]=Pop[j][a];
                 Gb[j]=Pop[j][b];
           }
              FitA=fitness(Ga,0);
              FitB=fitness(Gb,0);

              if (FitA>FitB){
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

              // perform transfusion and mutation on reals with a Gaussian vector mutation
              for (j=0;j<GSIZE;j++){
                      if (ran1(&idum)<RECPROB) Pop[j][l]=Pop[j][w];         //recombine
                      Pop[j][l]=Pop[j][l]+gasdev(&idum)*GAUSVECMUT;         //mutate
                      Pop[j][l]=Pop[j][l]>1?1-(Pop[j][l]-1):Pop[j][l];     //make sure new value stays between 0 and 1
                      Pop[j][l]=Pop[j][l]<0?fabs(Pop[j][l]):Pop[j][l];
              }

              // every generation write statistics to file (for plotting later)
              if ((i+1)%PSIZE==0){
                      fprintf(fp1,"%f\t%f\n",FitMax,FitTotal/PSIZE);
                      FitTotal=0;
                      FitMax=0;
              }
       }

       // get best individual in the population
       FitMax=0;
       ind=0;
       for (i=0;i<PSIZE;i++){
      for (j=0;j<GSIZE;j++)
                  Ga[j]=Pop[j][i];
           fit=fitness(Ga,0);
           if (fit>FitMax){
               FitMax=fit;
               ind = i;
           }
       }
       for (j=0;j<GSIZE;j++)
           Ga[j]=Pop[j][ind];

       // show example and tests runs with the best evolved individual (for plotting later)
       fit=fitness(Ga,2);
       fit=fitness(Ga,1);

       fclose(fp1);
       return(0);
}


/************************************************************************
* name:                   fitness
* description:  receives genome, does genotype-phenotype mapping and
*                           depending on the case does either the regular fitness
*                           evaluation which consists of 5 trials OR
*                           does the generalization test which runs 200 trials
*************************************************************************/
double fitness(double G[], int print){
    double f,temp,vel,startPos;
       int i,j,k;
       double T[NN];
       double W[NN][NN];
       double B[NN];
       FILE *fp;

       if (print==1) fp = fopen("ctrnnsan.dat","w");
       if (print==2) fp = fopen("gensan.dat","w");

       // genotype to phenotype mapping
       k=0;
       for   (i=0; i<NN; i++){
              for   (j=0; j<NN;      j++){
                      W[i][j]=G[k++]*2*RANGE-RANGE;
                      if (print==1) printf("w %f\n",W[i][j]);
              }
       }
       for   (i=0;i<NN;i++){
              T[i]=exp(G[k++]*4);
              if (print==1) printf("t %f\n",T[i]);
       }
       for   (i=0;i<NN;i++){
              B[i]=G[k++]*2*RANGE-RANGE;
              if (print==1) printf("b %f\n",B[i]);
       }

       // regular fitness evaluation
       if (print<2){
              f=0.0;
              for (i=0;i<REPEAT;i++){
                      vel=ran1(&idum)*VELRANGE;
                      startPos=ran1(&idum)*STARTPOSRANGE;
                      f += runSim(startPos,vel,T,W,B,fp,print);
              }
              f=f/REPEAT;
       }
       // generalization tests
       else{
              f=0.0;
              vel=0.0;
              startPos=0.0;
              for (i=0;i<200;i++){
                      temp=0;
                      startPos=0;
                      for (j=0;j<11;j++){
                             temp += runSim(startPos,vel,T,W,B,fp,0);
                             fprintf(fp,"%f\t",temp);
                             startPos+=10;
                      }
                      temp=temp/11;
                      fprintf(fp,"\n");
                      f += temp;
                      vel+=0.01;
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
double runSim(double start, double vel, double T[NN], double W[NN][NN], double B[NN], FILE *fp, int print){
       double f=0.0;
       double eI[NN];
       double V[NN];
       double SIGM[NN];
       int   i,j,k;
       double dist=0,temp;

       // initialize state of the CTRNN to random activations and external inputs to zero
       for   (i=0; i<NN;      i++){
              V[i]=-B[i]+(ran1(&idum)*2*RANDINIT-RANDINIT);
              eI[i]=0;
       }

       dist=start;

       // euler integration por LEN units of time
       for (i=0;i<TRIALTS;i++){

              // update position of the target
              dist+=TS*vel;

              // update sensory input
              // Santa's note: eI updated on only one node. Other nodes' eI always remain zero.
              eI[0]=dist/20;

              // calculate sigmoided outputs of the nodes
              for   (j=0;j<NN;j++){
                      temp=V[j]+B[j];
                      if (temp<-10) SIGM[j]=SIGMOID[0];
                      else if (temp>=10) SIGM[j]=SIGMOID[9999];
                      else SIGM[j]=SIGMOID[(int)(temp*500)+5000];
              }

              // update the nodes in the CTRNN
              for   (j=0;j<NN;j++){
                      temp=0;
                      for   (k=0;k<NN;k++)
                             temp +=     W[k][j]*SIGM[k];
                      V[j]=V[j]+TS*((1/T[j])*(-V[j]+temp+eI[j]));
              }

              // target output
              // Santa's note: output measured only from one node.
              if (i>EVALTS) f+=fabs(V[NN-1]-vel);

              // output node activations
        if (print){
                      for(j=0;j<NN;j++)
                             fprintf(fp,"%f\t",SIGM[j]);
                      fprintf(fp,"%f\t%f\t%f\n",eI[0],V[NN-1],vel);
              }
       }

       return(1-(f/(TRIALTS-EVALTS)));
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