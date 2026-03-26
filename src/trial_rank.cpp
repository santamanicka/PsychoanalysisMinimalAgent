#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include<math.h>
#include<float.h>
#include<limits.h>
#include<time.h>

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

#define NUMTRIALS 60
#define TRIALLENGTH 20
#define PSIZE 50

float ran1(long *idum);
float gasdev(long *idum);

int** genTrials(int[NUMTRIALS][TRIALLENGTH]);
void updRelRank(int*, int relRank[TRIALLENGTH], int);

long idum;

int main(void)
{
        //printf("starting simulation...\n");
		   idum = -time(0);
		   int   i,j;
           int **trialSet, nthtrial;
           int relRank[NUMTRIALS][TRIALLENGTH];
		   double temp=0.0;


           for(int num=0;num<100;num++)
		   {
			   trialSet = genTrials(relRank);
			   for(i=0;i<PSIZE;i++)
			   {
				   //for(j=0;j<TRIALLENGTH;j++)
					 //  printf("%d ",trialSet[i][j]);
				   //printf("\n");
				   for(j=0;j<TRIALLENGTH;j++)
				   {
					   if(j==10)
						   temp += relRank[i][j];
					   //printf("%d ",relRank[i][j]);
				   }
				   //printf("\n");
			   }
			   printf("Avg position 4 rank = %f\n", temp/PSIZE);
			   temp=0;
		   }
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
           int mark[30];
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
                           } while(mark[randnum]==1);
                           value = randnum + seq;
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