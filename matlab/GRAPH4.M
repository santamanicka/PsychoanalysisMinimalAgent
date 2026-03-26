load hopegraphdiff.dat;
load hopegraph.dat;
x=[];
rowsize = length(hopegraph(1,:));
colsize = length(hopegraph(:,1));
y=zeros(colsize,rowsize);
for i=1:rowsize
    x=[x i];
end
for i=1:colsize
    for j=1:rowsize
        y(i,j) = hopegraph(i,j);
    end
end
figure;
hold on;
for i=1:colsize
    %plot(x,y(i,:),'Color',[i/20 i/(i+10) i/(i+50)]);
    plot(x,y(i,:),'Color',[i/colsize 0 0]);
    pause;
end
hold off;

xdiff=[];
rowsizediff = length(hopegraphdiff(1,:));
colsizediff = length(hopegraphdiff(:,1));
ydiff=zeros(colsizediff,rowsizediff);
for i=1:rowsizediff
    xdiff=[xdiff i];
end
for i=1:colsizediff
    for j=1:rowsizediff
        ydiff(i,j) = hopegraphdiff(i,j);
    end
end
figure;
hold on;
for i=1:colsizediff
    %plot(x,y(i,:),'Color',[i/20 i/(i+10) i/(i+50)]);
    plot(xdiff,ydiff(i,:),'Color',[i/colsize 0 0]);
    pause(0.5);
end
hold off;