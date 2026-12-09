using Plots


function visualize(T, T_s, t)
# Połączenie temperatury gruntu i atmosfery
    temperatures = vcat(T_s, T) .- 273.15

    M = repeat(reshape(temperatures, :, 1), 1, 20)

    p = heatmap(
        1:20,
        0:length(T),
        M,
        title = "Time: $(round(t/3600, digits=2)) h",
        ylabel = "Layer (0 = ground)",
        colorbar_title = "Temperature [°C]",
        clims = (15, 80),
        c = :turbo,
        xticks = false,
        size = (450, 750),
        reuse = true
    )

    gui(p)

end




function main()
#---Parametry fizyczne---
I=800.0 #natężenie promieniowania słonecznego [W/m^2]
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

L=100.0 #wysokość atmosfery [m]
N=100 #liczba warstw atmosfery
dz=L/N #grubość warstwy atmosfery [m]
T0=293.15 #temperatura początkowa [K]

dt=1.0 #krok czasowy [s]
t_max=6*3600.0 #czas symulacji [s]
steps=Int(t_max/dt) #liczba kroków czasowych


z=range(dz/2,L-dz/2,length=N)
T=fill(T0,N) #Warunki początkowe temperatury w atmosferze [K]
T_new=copy(T) #Tablica do przechowywania nowych wartości temperatury [K]

T_s=T0 #temperatura powierzchni ziemii [K]
T_s_new=T_s #nowa wartość temperatury powierzchni ziemii [K]


Q_solar=(1-A)*I #energia pochłonięta przez powierzchnię [W/m^2]
epsilon_atm=1-exp(-kappa*dz)


C_s=rho_s*c_s*d_s #pojemność cieplna powierzchni ziemii [J/m^2K]
alpha=lambda/(rho*cp) #współczynnik dyfuzji ciepła powietrza [m^2/s]
K=alpha+K_turb #współczynnik dyfuzji ciepła powietrza z uwzględnieniem turbulencji [m^2/s]
C_atm=rho*cp*dz #pojemność cieplna warstwy atmosfery [J/m^2K]

#---Symulacja---

F_up=zeros(N+1) #strumień ciepła w górę [W/m^2]
F_down=zeros(N+1) #strumień ciepła w dół [W/m^2]
q=zeros(N+1) #Ciepło w atmosferze [W/m^3]

F_down[end]=300.0

#--zabezpieczenie przed błędem numerycznym--
r=K*dt/dz^2
if r>0.5
        error("Unstable simulation. Reduce dt or increase dz.")
end
#---stan startowy---
visualize(T, T_s, 0.0)

#---pętla symulacji---

for n in 1:steps
    for i in N:-1:1
        F_down[i]=(1-epsilon_atm)*F_down[i+1]+epsilon_atm*sigma*T[i]^4
    end

    F_up[1]=epsilon*sigma*T_s^4+(1-epsilon)*F_down[1]
    
    for i in 1:N
        F_up[i+1]=(1-epsilon_atm)*F_up[i]+epsilon_atm*sigma*T[i]^4
    end

    H=h*(T_s-T[1])
    q[1]=H

    for i in 1:(N-1)
        q[i+1]=-rho*cp*K*(T[i+1]-T[i])/dz
    end

    q[end]=0.0
    T_s_new=T_s+(Q_solar+F_down[1]-F_up[1]-H)*dt/C_s

    for i in 1:N
        R=epsilon_atm*(F_up[i]+F_down[i+1]-2*sigma*T[i]^4)
        T_new[i]=T[i]+dt/C_atm*(q[i]-q[i+1]+R)
    end

    T, T_new=T_new, T
    T_s=T_s_new

    if n%120==0
        visualize(T, T_s, n*dt)
        sleep(0.05)
    end
end
println("Simulation completed.")
println("Ground temperature: ",T_s - 273.15," °C")
end

main()