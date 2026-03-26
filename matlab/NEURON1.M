load hopegraph1.dat;
x=[];
rowsize = length(hopegraph1(1,:));
colsize = length(hopegraph1(:,1));
y=zeros(colsize,rowsize);
for i=1:rowsize
    x=[x i];
end
for i=1:colsize
    for j=1:rowsize
        y(i,j) = hopegraph1(i,j);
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
