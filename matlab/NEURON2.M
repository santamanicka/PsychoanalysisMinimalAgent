load hopegraph2.dat;
x=[];
rowsize = length(hopegraph2(1,:));
colsize = length(hopegraph2(:,1));
y=zeros(colsize,rowsize);
for i=1:rowsize
    x=[x i];
end
for i=1:colsize
    for j=1:rowsize
        y(i,j) = hopegraph2(i,j);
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
