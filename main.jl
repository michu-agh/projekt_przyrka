using Plots
using SparseArrays
using LinearAlgebra


function visualize(T, T_s, t) # Funkcja odpowiedzialna za wyswietlanie temperatury atmosfery i powierzchni. Inputy: macierz temperatury atmosfery, wektor temperatury powierzchni i czas symulacji.
# Połączenie temperatury gruntu i atmosfery

    hour=mod(t/3600,24)
    day=floor(Int, t/86400)+1

    M = vcat(reshape(T_s, 1, :), T) .- 273.15 # zamiana wektora temp. powierzchni, na macierz jednowierszowa, vcat laczy powierzchnie i atmosfere w jedna macierz, przejscie ze stopni na kelviny

    p = heatmap( #heatmap tworzy mapę temperatury, a gui ją wyświetla
        1:size(T,2),
        0:size(T,1),
        M,
        title = "Day $day, hour: $(round(hour, digits=2)) h",
        xlabel="Horizontal position (m)",
        ylabel = "Layer (0 = ground)",
        colorbar_title = "Temperature [°C]",
        clims = (-10, 60),
        c = :turbo,
        size = (450, 750),
        reuse = true
    )

    gui(p)

end
"""
    pressure_solver(Nz, Nx, dx, dz) 
Przygotowuje uklad rownan do wyznaczenia cisnienia w atmosferze
# Argumenty
-`Nz`: liczba komorek w pionie
-`Nx`: liczba komorek w poziomie
-`dx`: wymiary komorki w osi x
-`dz`: wymiary komorki w osi z
# Wyjasnienie dzialania
N- wylicza liczbe komorek, tworzy macierz o wymiarach NxN
# Zwraca przygotowuje rowiazanie rownania poissona dla cisneinia
"""
function pressure_solver(Nz, Nx, dx, dz) 
    N=Nz*Nx
    A=spzeros(N, N)
    # Petla kazdej komórce przypisuje numer k
    for j in 1:Nx, i in 1:Nz 
        k=i+(j-1)*Nz
        
        # Petla przechodzi przez 4 sasiadow komorki k
        for (di, dj, c) in ((-1, 0, 1/dz^2), (1, 0, 1/dz^2), (0, -1, 1/dx^2), (0, 1, 1/dx^2))
            ii=i+di
            jj=j+dj
            # Petla sprawdzajaca, czy na komorka znajduje się w zakresie symulacji, przypisuje do komorki przczynek c od odzialywania z innymi komorkami
            if 1<=ii<=Nz && 1<=jj<=Nx
                l=ii+(jj-1)*Nz
                A[k,k]+=c
                A[k,l]-=c
            end
        end
    end

    return cholesky(Symmetric(A[2:end, 2:end]))
end

"""
    wind(v, left, center, right, d)
Oblicza pochodna pochodna przestrzenna
# Argumenty
- `v`: predkosc wiatru
- `left`: wartosc w komorce po lewej
- `right`: wartosc w komorce po prawej
- `center`: wartosc w aktualnie rozpatrywanej komorce
- `d`: odleglosc miedzy komorkami
"""
function wind(v, left, center, right, d)
    if v>=0
        return (center-left)/d
    else
        return (right-center)/d
    end
end

"""
    laplasjan(center, left, right, bottom, top, dx, dz)
wyznacza laplasjan typu ∇²f = ∂²f/∂x² + ∂²f/∂z², dla dyfuzji pędow pomiedzy srodkowa komorka a sąsiadami
# Argumenty
- `center`: polozenie srodkowej komorki, reszta to sasiedzi
- `left`: polozenie lewej
- `right`: polozenie prawej komorki
- `bottom`: polozenie dolnej komorki
- `top`: polozenie gornej komorki
- `dx`: wielkosc komorki pozioma
- `dz`: wielkosc komorki pionowa
# 
"""
function laplasjan(center, left, right, bottom, top, dx, dz)
    return (right-2*center+left)/dx^2+(top-2*center+bottom)/dz^2
end
"""
    flow!(u, w, p, u_new, w_new, T, rho, nu, g, beta, T0, dx, dz, dt, solver)
Realizuje uproszczone, dwuwymiarowe równania Naviera–Stokesa z przybliżeniem Boussinesqa. 
# Argumenty
- `u`: Aktualna prędkość pozioma powietrza.
- `w`: Aktualna prędkość pionowa powietrza.
- `p`: Pole ciśnienia.
- `u_new`: Tablica przechowująca nowe wartości prędkości poziomej.
- `w_new`: Tablica przechowująca nowe wartości prędkości pionowej.
- `T`: Temperatura atmosfery.
- `rho`: Gęstość powietrza.
- `nu`: Lepkość kinematyczna powietrza.
- `g`: Przyspieszenie ziemskie.
- `beta`: Współczynnik rozszerzalności cieplnej.
- `T0`: Temperatura odniesienia.
- `dx`: Rozmiar komórki siatki w kierunku poziomym.
- `dz`: Rozmiar komórki siatki w kierunku pionowym.
- `dt`: Krok czasowy symulacji.
- `solver`: Gotowy solver równania ciśnienia.

"""
function flow!(u, w, p, u_new, w_new, T, rho, nu, g, beta, T0, dx, dz, dt, solver)
    Nz, Nx=size(T) # rozmiary siatki

    for j in 2:Nx, i in 1:Nz
        # Prekdkosci poziome w komorkach sasiadow
        ul=u[i,j-1]
        ur=u[i,j+1]
        ub=u[max(i-1,1),j]
        ut=u[min(i+1,Nz),j]

        uc=u[i,j]
        
        # wc oblicza srednia pionowa predkosc siatki w miejscu, w ktorym obliczamy u
        wc=(w[i,j-1]+w[i+1,j-1]+w[i,j]+w[i+1,j])/4

        #wyliczanie adwekcji jako funkcji transportu poziomego i pionowego, 
        #do obliczenia pochodnych wykorzystujemy odpowiedniego sasiada zaleznie od kierunku przeplywu
        advection=uc*wind(uc, ul, uc, ur, dx)+wc*wind(wc, ub, uc, ut, dz)

        # dyfuzja wynikajaca z lepkosci powietrza 
        diffusion=nu*laplasjan(uc, ul, ur, ub, ut, dx, dz)
        # aktualizowanie predkosc
        u_new[i,j]=uc+dt*(-advection+diffusion)
    end

    # analogicznie jak dla petli predkosci poziomych, robimy dla predkosci pionowych, z tym, ze dochodzi sila wyporu
    for j in 1:Nx, i in 2:Nz
        wl=w[i,max(j-1,1)]
        wr=w[i,min(j+1,Nx)]
        wb=w[i-1,j]
        wt=w[i+1,j]

        wc=w[i,j]
        uc=(u[i-1,j]+u[i-1,j+1]+u[i,j]+u[i,j+1])/4

        advection=uc*wind(uc, wl, wc, wr, dx)+wc*wind(wc, wb, wc, wt, dz)

        diffusion=nu*laplasjan(wc, wl, wr, wb, wt, dx, dz)

        # Sila wyporu wynikajaca z roznicy temperatur miedzy warstwami, 
        # z niej powsataja ruchy konwekcyjne
        T_face=(T[i-1,j]+T[i,j])/2
        buoyancy=g*beta*(T_face-T0)

        w_new[i,j]=wc+dt*(-advection+diffusion+buoyancy)
    end

    #---warunki brzegowe---
    u_new[:,1].=0.0
    u_new[:,end].=0.0
    w_new[1,:].=0.0
    w_new[end,:].=0.0

    # Macierz bedzie przechowywala prawa strone rownania Poissona
    rhs=zeros(Nz, Nx)

    # Obliczanie dywergencji powietrza, sprawdzenie czy z komorki wyplywa tyle samo powietrza ile do niej wplywa
    for j in 1:Nx, i in 1:Nz
        divergence=(u_new[i,j+1]-u_new[i,j])/dx+(w_new[i+1,j]-w_new[i,j])/dz
        rhs[i, j]=-rho/dt * divergence
    end

    p[1]=0.0 # punkt odniesienia dla cisnienia
    p[2:end].=solver\rhs[2:end]
    
    # korekta predkosci przez cisnienie, na kazdym elemencie macierzy, najpierw predkosci wstepne, a potem je korygujemy
    u.=u_new
    w.=w_new

    for j in 2:Nx, i in 1:Nz
        u[i,j]-=dt/rho*(p[i,j]-p[i,j-1])/dx
    end

    for j in 1:Nx, i in 2:Nz
        w[i,j]-=dt/rho*(p[i,j]-p[i-1,j])/dz
    end

end

function main()
#---Parametry fizyczne i warunki symulacji---
g=9.81 #przyspieszenie ziemskie [m/s^2]
I_max=800.0 #natężenie promieniowania słonecznego [W/m^2]
sigma=5.67e-8 #stała Stefana-Boltzmanna [W/m^2K^4]
h=10.0 #współczynnik wymiany ciepła [W/m^2K]
rho=1.2 #gęstość powietrza [kg/m^3]
cp=1005.0 #pojemność cieplna powietrza [J/kgK]
lambda=0.025 #współczynnik przewodzenia ciepła powietrza [W/mK]
K_turb=0.1 #współczynnik turbulencji [m^2/s]
T0=293.15 #temperatura początkowa [K]
kappa=0.005


Lz=100.0 #wysokość atmosfery [m]
Lx=100.0 #szerokość atmosfery [m]
Nz=50 #Liczba wierszy atmosfery
Nx=50 #liczba kolumn atmosfery
dz=Lz/Nz #grubość wiersza atmosfery [m]
dx=Lx/Nx #grubość kolumny atmosfery [m]

u=zeros(Nz, Nx+1) #prędkość w osi x [m/s]
w=zeros(Nz+1, Nx) #prędkość w osi z [m/s]
p=zeros(Nz,Nx) #Różnice ciśnień [Pa]

u_new=copy(u)
w_new=copy(w)

# Tworzenie powierzchni i zbiornika wodnego

rho_s=fill(1600.0, Nx) #gęstość powierzchni ziemii [kg/m^3]
c_s=fill(800.0, Nx) #Współczynnik pojemności cieplnej powierzchni ziemii [J/kgK]
d_s=fill(0.1, Nx) #efektywna grubość ogrzewanej warstwy powierzchni ziemii [m]
A=fill(0.2, Nx) #albedo
epsilon=fill(0.90, Nx) #emisyjność powierzchni ziemii
beta=1.0/T0 #współczynnik rozszerzalności cieplnej powietrza [1/K]
nu=0.1 #efektywna lepkość powietrza [m^2/s] - umownie przyjmujemy 

dt=0.1 #krok czasowy [s]
t_max=20*3600 #czas symulacji [s]
t_start=7*3600 #czas rozpoczęcia symulacji [s]
steps=Int(t_max/dt) #liczba kroków czasowych

water=18:33 #Położenie zbiornika z wodą
rho_s[water].=998.0 #gęstość powierzchni wody [kg/m^3]
c_s[water].=4180.0 #Współczynnik pojemności cieplnej powierzchni wody [J/kgK]
d_s[water].=1.0 #efektywna grubość ogrzewanej warstwy powierzchni wody [m]
A[water].=0.08 #albedo powierzchni wody
epsilon[water].=0.97 #emisyjność powierzchni wody


z=range(dz/2,Lz-dz/2,length=Nz)
x=range(dx/2,Lx-dx/2,length=Nx)

T=fill(T0, Nz, Nx) #Warunki początkowe temperatury w atmosferze [K]
T_new=copy(T) #Tablica do przechowywania nowych wartości temperatury [K]

T_s=fill(T0, Nx) #temperatura powierzchni ziemii [K]
T_s_new=copy(T_s) #nowa wartość temperatury powierzchni ziemii [K]

epsilon_atm=1-exp(-kappa*dz)

I(t)=I_max*max(sin(2pi*(t-21600)/86400), 0.0) #natężenie promieniowania słonecznego [W/m^2]

C_s=rho_s.*c_s.*d_s #pojemność cieplna powierzchni ziemii [J/m^2K]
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
visualize(T, T_s, t_start)

#---pętla symulacji---

solver=pressure_solver(Nz, Nx, dx, dz)

# Nasza petla wykonuje się 720 000 razy

for n in 1:steps
    # aktualizacja ruchu pwietrza
    flow!(u, w, p, u_new, w_new, T, rho, nu, g, beta, T0, dx, dz, dt, solver)
    # kontrola stabilnosci numerycznej
    CFL = dt*(maximum(abs,u)/dx +
          maximum(abs,w)/dz)

    D = 2*dt*max(K,nu)*(1/dx^2+1/dz^2)

    B = h*dt/(rho*cp*dz)

    if CFL+D+B > 0.9
        error("Unstable simulation. Reduce dt.")
    end

    # energia pochlania w czasie t przez powierzchnie A, Albedo okresla ile zostaje odbite, ile pochloniete
    t=t_start+(n-1)*dt
    Q_solar=(1 .-A).*I(t)
    
    # Promieniowanie cieplne atmosfery, zgodnie z prawem Stefana-Boltzmana- kazda warstwa atmosfery przepuszcza czesc promieniowania z gory 
    # i ma swoje wlasne promieniowanie
    for i in Nz:-1:1, j in 1:Nx
        F_down[i, j]=(1-epsilon_atm)*F_down[i+1, j]+epsilon_atm*sigma*T[i, j]^4
    end
    # analogicznie dla promieniowania skierowanemu ku górze
    F_up[1, :].=epsilon.*sigma.*T_s.^4 .+(1 .-epsilon).*F_down[1, :]
    
    for i in 1:Nz, j in 1:Nx
        F_up[i+1, j]=(1-epsilon_atm)*F_up[i, j]+epsilon_atm*sigma*T[i, j]^4
    end
    # wymiana ciepla miedzy gruntem a powietrzem
    H=h*(T_s.-T[1, :])
    qz[1, :].=H
  
    qz[end, :].=0.0
    qx[:, 1].=0.0
    qx[:, end].=0.0

    # aktualizacja temperatury powierzchni
    T_s_new.=T_s.+(Q_solar.+F_down[1, :].-F_up[1, :].-H).*dt./C_s

    # transport ciepla w atmosferze w osi poziomej
    for j in 1:(Nx-1), i in 1:Nz
        velocity=u[i,j+1]
        T_face=velocity>=0 ? T[i,j] : T[i,j+1]
        qx[i,j+1]=-rho*cp*K*(T[i,j+1]-T[i,j])/dx+rho*cp*velocity*(T_face-T0)
    end
    
    # transport ciepla w atmosferze w osi pionowej
    for j in 1:Nx, i in 1:(Nz-1)
        velocity=w[i+1,j]
        T_face=velocity>=0 ? T[i,j] : T[i+1,j]
        qz[i+1,j]=-rho*cp*K*(T[i+1,j]-T[i,j])/dz+rho*cp*velocity*(T_face-T0)
    end

    # Petla aktualizujaca temperature atmosfery
    for i in 1:Nz, j in 1:Nx
        R=epsilon_atm*(F_up[i, j]+F_down[i+1, j]-2*sigma*T[i, j]^4)

        vertical=(qz[i,j]-qz[i+1,j])/dz
        horizontal=(qx[i,j]-qx[i,j+1])/dx
        radiation=R/dz

        T_new[i, j]=T[i, j]+dt/(rho*cp)*(vertical+horizontal+radiation)
    end
    # zamiana macierzy

    T, T_new=T_new, T
    T_s, T_s_new=T_s_new, T_s

    # wyswietlanie wynikow 
    if n%120==0
        visualize(T, T_s, t_start+n*dt)
        println("Max u: ", maximum(abs,u), " m/s")
        println("Max w: ", maximum(abs,w), " m/s")
        sleep(0.05)
    end
end
println("Simulation completed.")
println("Ground temperature: ",T_s .- 273.15," °C")
end

main()