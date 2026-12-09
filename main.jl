using Plots


function visualize(T, T_s, t)
# Połączenie temperatury gruntu i atmosfery

    hour=mod(t/3600,24)
    day=floor(Int, t/86400)+1

    M = vcat(reshape(T_s, 1, :), T) .- 273.15

    p = heatmap(
        1:size(T,2),
        0:size(T,1),
        M,
        title = "Day $day, hour: $(round(hour, digits=2)) h",
        xlabel="Horizontal position (m)",
        ylabel = "Layer (0 = ground)",
        colorbar_title = "Temperature [°C]",
        clims = (-10, 80),
        c = :turbo,
        size = (450, 750),
        reuse = true
    )

    gui(p)

end




function main()
#---Parametry fizyczne---
I_max=800.0 #natężenie promieniowania słonecznego [W/m^2]
A=0.2 #albedo
sigma=5.67e-8 #stała Stefana-Boltzmanna [W/m^2K^4]
epsilon=0.90 #emisyjność powierzchni ziemii
h=10.0 #współczynnik wymiany ciepła [W/m^2K]
rho_s=1600.0 #gęstość powierzchni ziemii [kg/m^3]
c_s=800.0 #Współczynnik pojemności cieplnej powierzchni ziemii [J/kgK]
d_s=0.1 #efektywna grubość ogrzewanej warstwy powierzchni ziemii [m]
rho=1.2 #gęstość powietrza [kg/m^3]
cp=1005.0 #pojemność cieplna powietrza [J/kgK]
lambda=0.025 #współczynnik przewodzenia ciepła powietrza [W/mK]
K_turb=0.1 #współczynnik turbulencji [m^2/s]
kappa=0.005


#---Warunki symulacji---

Lz=100.0 #wysokość atmosfery [m]
Lx=100.0 #szerokość atmosfery [m]
Nz=50 #Liczba wierszy atmosfery
Nx=50 #liczba kolumn atmosfery
dz=Lz/Nz #grubość wiersza atmosfery [m]
dx=Lx/Nx #grubość kolumny atmosfery [m]

T0=293.15 #temperatura początkowa [K]

dt=1.0 #krok czasowy [s]
t_max=86400.0 #czas symulacji [s]
steps=Int(t_max/dt) #liczba kroków czasowych


z=range(dz/2,Lz-dz/2,length=Nz)
x=range(dx/2,Lx-dx/2,length=Nx)
T=fill(T0, Nz, Nx) #Warunki początkowe temperatury w atmosferze [K]
T_new=copy(T) #Tablica do przechowywania nowych wartości temperatury [K]

T_s=fill(T0, Nx) #temperatura powierzchni ziemii [K]
T_s_new=copy(T_s) #nowa wartość temperatury powierzchni ziemii [K]

epsilon_atm=1-exp(-kappa*dz)
I(t)=I_max*(1-A)*max(sin(2pi*(t-21600)/86400), 0.0) #natężenie promieniowania słonecznego [W/m^2]

C_s=rho_s*c_s*d_s #pojemność cieplna powierzchni ziemii [J/m^2K]
alpha=lambda/(rho*cp) #współczynnik dyfuzji ciepła powietrza [m^2/s]
K=alpha+K_turb #współczynnik dyfuzji ciepła powietrza z uwzględnieniem turbulencji [m^2/s]
C_atm=rho*cp*dz #pojemność cieplna warstwy atmosfery [J/m^2K]

#---Symulacja---

F_up=zeros(Nz+1, Nx) #strumień ciepła w górę [W/m^2]
F_down=zeros(Nz+1, Nx) #strumień ciepła w dół [W/m^2]
qz=zeros(Nz+1, Nx) #Ciepło w atmosferze [W/m^2]
qx=zeros(Nz, Nx+1) #Ciepło w atmosferze [W/m^2]
F_down[end, :].=300.0
#--zabezpieczenie przed błędem numerycznym--
r=K*dt*(1/dz^2+1/dx^2)
if r>0.5
        error("Unstable simulation. Reduce dt or increase dz.")
end
#---stan startowy---
visualize(T, T_s, 0.0)

#---pętla symulacji---

for n in 1:steps
    for i in Nz:-1:1, j in 1:Nx
        F_down[i, j]=(1-epsilon_atm)*F_down[i+1, j]+epsilon_atm*sigma*T[i, j]^4
    end

    F_up[1, :]=epsilon*sigma*T_s.^4+(1-epsilon).*F_down[1, :]
    
    for i in 1:Nz, j in 1:Nx
        F_up[i+1, j]=(1-epsilon_atm)*F_up[i, j]+epsilon_atm*sigma*T[i, j]^4
    end

    H=h*(T_s.-T[1, :])
    qz[1, :].=H

    for i in 1:(Nz-1), j in 1:Nx
        qz[i+1, j]=-rho*cp*K*(T[i+1, j]-T[i, j])/dz
    end

    for i in 1:Nz, j in 1:(Nx-1)
        qx[i, j+1]=-rho*cp*K*(T[i, j+1]-T[i, j])/dx
    end
    t=(n-1)*dt
    qz[end, :].=0.0
    qx[:, 1].=0.0
    qx[:, end].=0.0

    T_s_new.=T_s.+(I(t).+F_down[1, :].-F_up[1, :].-H).*dt/C_s

    for i in 1:Nz, j in 1:Nx
        R=epsilon_atm*(F_up[i, j]+F_down[i+1, j]-2*sigma*T[i, j]^4)

        vertical=(qz[i,j]-qz[i+1,j])/dz
        horizontal=(qx[i,j]-qx[i,j+1])/dx
        radiation=R/dz

        T_new[i, j]=T[i, j]+dt/(rho*cp)*(vertical+horizontal+radiation)
    end

    T, T_new=T_new, T
    T_s, T_s_new=T_s_new, T_s

    if n%120==0
        visualize(T, T_s, n*dt)
        sleep(0.05)
    end
end
println("Simulation completed.")
println("Ground temperature: ",T_s .- 273.15," °C")
end

main()