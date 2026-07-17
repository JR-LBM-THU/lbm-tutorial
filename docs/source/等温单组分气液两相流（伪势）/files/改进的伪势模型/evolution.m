function f = evolution(f,e)
%EVOLUTION 对九个分布函数执行周期性迁移。

for direction = 1:9
    f(direction,:,:) = circshift( ...
        f(direction,:,:),[0,round(e(direction,:))]);
end
end
