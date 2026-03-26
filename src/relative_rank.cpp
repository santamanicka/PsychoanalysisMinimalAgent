#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include<math.h>
#include<float.h>
#include<limits.h>
#include<time.h>
#define PSIZE 20

void updPopRank(int popFitness[PSIZE], int popRank[PSIZE], int oldFit, int newFit, int pos);

int main()
{
	//double popFitness[50]={0.585000,0.517500,0.598333,0.553333,0.495000,0.505833,0.546667,0.595000,0.565000,0.615000,0.595000,0.508333,0.482500,0.496667,0.482500,0.459167,0.531667,0.558333,0.596667,0.569167,0.497500,0.487500,0.534167,0.470000,0.555000,0.540833,0.584167,0.530000,0.609167,0.646667,0.490833,0.461667,0.565000,0.527500,0.472500,0.580833,0.547500,0.491667,0.515833,0.485000,0.492500,0.548333,0.550000,0.485833,0.535000,0.552500,0.515000,0.509167,0.525000,0.563333};
	//int popRank[50]={8,30,4,18,38,35,22,6,13,2,7,34,45,37,46,50,26,16,5,12,36,42,25,48,17,23,9,27,3,1,41,49,14,28,47,10,11,40,31,44,39,21,20,43,24,19,32,33,29,15};
	/*
	popFitness[0] = 0.3;
	popFitness[1] = 0.2;
	popFitness[2] = 0.1;
	popFitness[3] = 0.4;
	popFitness[4] = 0.5;

	popRank[0] = 3;
	popRank[1] = 4
	popRank[2] = 5;
	popRank[3] = 2;
	popRank[4] = 1;
	*/

	int popFitness[20]={18,5,23,26,10,9,8,3,11,16,6,14,2,22,19,24,15,17,1,21};
	int popRank[20]={14,4,18,20,8,7,6,3,9,12,5,10,2,17,15,19,11,13,1,16};

	int pos = 17;
	int oldFit = 17;
	int newFit = 4;
	popFitness[pos]=newFit;

	updPopRank(popFitness,popRank,oldFit,newFit,pos);

	for(int i=0;i<20;i++)
		printf("%d ",popFitness[i]);

	printf("\n");

	for(int i=0;i<20;i++)
		printf("%d ",popRank[i]);
	printf("\n");
}

void updPopRank(int popFitness[PSIZE], int popRank[PSIZE], int oldFit, int newFit, int pos)
{
        int CandRank, insRank, currRank;
        int slideup=0, slidedown=0;
        int currVal;

        if(newFit<oldFit)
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

        for (int j=0; j<PSIZE; j++)
        {
                if(j == pos)
                        continue;
                currVal = popFitness[j];
                currRank = popRank[j];
                if(slideup)
                {
                        if(currVal < oldFit && currVal > newFit)
                        {
                                popRank[j] = popRank[j] + 1;
                                if(currRank < insRank)
                                        popRank[pos] = insRank = currRank;
                        }
                }
                else
                {
                        if(currVal > oldFit && currVal < newFit)
                        {
                                popRank[j] = popRank[j] - 1;
                                if(currRank > insRank)
                                        popRank[pos] = insRank = currRank;
                        }
                }
        }
}
