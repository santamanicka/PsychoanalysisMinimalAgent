load hopegraph5.dat;
x=[];
rowsize = length(hopegraph5(1,:));
colsize = length(hopegraph5(:,1));
y=zeros(colsize,rowsize);
for i=1:rowsize
    x=[x i];
end
for i=1:colsize
    for j=1:rowsize
        y(i,j) = hopegraph5(i,j);
    end
end
figure;
hold on;
for i=1:colsize
    %plot(x,y(i,:),'Color',[i/20 i/(i+10) i/(i+50)]);
    plot(x,y(i,:),'Color',[i/colsize 0 0]);
    pause(0.5);
end
hold off;

load hopegraph6.dat;
load hopegraph7.dat;
load hopegraph8.dat;
load hopegraph9.dat;
drawfigure(hopegraph6);  
drawfigure(hopegraph7);
drawfigure(hopegraph8);
drawfigure(hopegraph9);
