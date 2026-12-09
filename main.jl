using Plots

function main()
L=1
a=1e-4

N=101
dz=L/(N-1)
dt=0.1
t_max=2000

steps=Int(t_max/dt)

z=range(0, L, length=N)

T=fill(20.0, N)

T[1]=150
T[end]=0

T_new=copy(T)

r=dt*a/dz^2

save_step=50

anim=@animate for n in 1:steps
    for i in 2:(N-1)
        T_new[i]=T[i] + r*(T[i+1]-2*T[i]+T[i-1])
    end
    T, T_new = T_new, T

     M = repeat(reshape(T, 1, :), 20, 1)

            heatmap(
                z,
                1:20,
                M,
                xlabel = "Height [m]",
                ylabel = "",
                title = "Heat transport, t = $(round(n*dt, digits=1)) s",
                colorbar_title = "Temperature [°C]",
                clims = (0, 100),
                c = :plasma,
                yticks = false,
                legend = false,
                size = (900, 250)
            )
end every save_step

gif(anim, "heat_transport.gif", fps = 10)

end

main()