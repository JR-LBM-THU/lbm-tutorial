function f = evolution(f,e)
%EVOLUTION 对九个方向的分布函数执行周期性迁移。

for k = 1:9
    f(k,:,:) = circshift(f(k,:,:),[0,round(e(k,:))]);
end
end
