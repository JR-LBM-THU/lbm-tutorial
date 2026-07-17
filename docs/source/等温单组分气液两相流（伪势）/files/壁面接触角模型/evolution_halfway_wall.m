function f = evolution_halfway_wall(f,e)
%EVOLUTION_HALFWAY_WALL 执行x周期迁移和上下壁面半格反弹。

[~,nx,ny] = size(f);
opposite = [1,4,5,2,3,8,9,6,7];
f_streamed = zeros(size(f));

for direction = 1:9
    ex = round(e(direction,1));
    ey = round(e(direction,2));
    distribution = squeeze(f(direction,:,:));
    if ey==0
        moved = circshift(distribution,ex,1);
        f_streamed(direction,:,:) = reshape(moved,1,nx,ny);
    elseif ey==1
        moved = circshift(distribution(:,1:ny-1),ex,1);
        f_streamed(direction,:,2:ny) = reshape(moved,1,nx,ny-1);
        f_streamed(opposite(direction),:,ny) = ...
            reshape(distribution(:,ny),1,nx);
    else
        moved = circshift(distribution(:,2:ny),ex,1);
        f_streamed(direction,:,1:ny-1) = reshape(moved,1,nx,ny-1);
        f_streamed(opposite(direction),:,1) = ...
            reshape(distribution(:,1),1,nx);
    end
end
f = f_streamed;
end
