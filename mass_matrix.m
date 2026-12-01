function M=mass_matrix(t,y,VSI,VP,VSG)
VG=y(1);
M=diag([1,VG,VG,VG,VG,VG,VSI,VP,VSG,VSG]);
end
