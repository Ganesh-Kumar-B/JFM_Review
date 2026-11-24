# CC =/home/apps/client_apps/CP2K/openMPI/3.1.0/GCC-7.3.0/install/bin/mpicxx
CC =/usr/bin/mpicxx
CFLAGS =-O3 -mavx -DAVX -std=c++11
INC =-I/src/advection \
	-I/src/boundaryConditions \
	-I/src/collide \
	-I/src/communication \
	-I/src/equilibrium \
	-I/src/etc \
	-I/src/geometry \
	-I/src/grid \
	-I/src/initialConditions \
	-I/src/io \
	-I/src/lattice \
	-I/src/utilities \
	-I/src/boundaryConditions/bounceback

OBJDIR = ../obj
VPATH = $(OBJDIR)

all : haha

haha :	./obj/vortexRing.o \
	./obj/procInfo3D.o \
	./obj/D3RQ41.o \
	./obj/pack41.o \
	./obj/partial_pack41.o \
	./obj/partial_send_recv_41.o \
	./obj/marker.o \
	./obj/equilibrium41.o \
	./obj/initialConditions.o \
	./obj/collide41_helper.o \
	./obj/collide41.o \
	./obj/collide41_SIMD.o \
	./obj/ioStreamGrid.o \
	./obj/send_recv_41.o \
	./obj/communication41.o \
	./obj/partialCommunication41.o \
	./obj/boundaryCondition.o \
	./obj/inletOutlet.o \
	./obj/advection41.o \
	./obj/bounceBack41_withForce.o \
	./obj/diffuseBounceBack41_withForce.o \
	./obj/diffuse41.o \
	./obj/pvts.o \
	./obj/restart.o \
	./obj/perlinNoise.o \
	./obj/noiseFunctions.o \
	./obj/marker_list.o \
	./obj/bounceback_list.o

	$(CC) $(CFLAGS) -no-pie ./obj/vortexRing.o \
	./obj/procInfo3D.o \
	./obj/D3RQ41.o \
	./obj/pack41.o \
	./obj/partial_pack41.o \
	./obj/partial_send_recv_41.o \
	./obj/marker.o \
	./obj/equilibrium41.o \
	./obj/initialConditions.o \
	./obj/collide41_helper.o \
	./obj/collide41.o \
	./obj/collide41_SIMD.o \
	./obj/ioStreamGrid.o \
	./obj/send_recv_41.o \
	./obj/communication41.o \
	./obj/partialCommunication41.o \
	./obj/boundaryCondition.o \
	./obj/inletOutlet.o \
	./obj/advection41.o \
	./obj/bounceBack41_withForce.o \
	./obj/diffuseBounceBack41_withForce.o \
	./obj/diffuse41.o \
	./obj/pvts.o \
	./obj/restart.o \
	./obj/perlinNoise.o \
	./obj/noiseFunctions.o \
	./obj/marker_list.o \
	./obj/bounceback_list.o \
	-o reTau.out

./obj/vortexRing.o : ./main/vortexRing.C
	$(CC) $(CFLAGS) -c $(INC) -o ./obj/vortexRing.o ./main/vortexRing.C  

./obj/procInfo3D.o : ./src/communication/procInfo3D.C
	$(CC) $(CFLAGS) -c $(INC) -o ./obj/procInfo3D.o ./src/communication/procInfo3D.C
	
./obj/D3RQ41.o : ./src/lattice/D3RQ41.C
	$(CC) $(CFLAGS) -c $(INC) -o ./obj/D3RQ41.o  ./src/lattice/D3RQ41.C

./obj/pack41.o : ./src/communication/pack41.C
	$(CC) $(CFLAGS) -c $(INC) -o ./obj/pack41.o  ./src/communication/pack41.C

./obj/partial_pack41.o : ./src/communication/partial_pack41.C
	$(CC) $(CFLAGS) -c $(INC) -o ./obj/partial_pack41.o  ./src/communication/partial_pack41.C

./obj/marker.o : ./src/geometry/marker.C
	$(CC) $(CFLAGS) -c $(INC) -o ./obj/marker.o  ./src/geometry/marker.C

./obj/equilibrium41.o : ./src/equilibrium/equilibrium41.C
	$(CC) $(CFLAGS) -c $(INC) -o ./obj/equilibrium41.o  ./src/equilibrium/equilibrium41.C

./obj/initialConditions.o : ./src/initialConditions/initialConditions.C
	$(CC) $(CFLAGS) -c $(INC) -o ./obj/initialConditions.o  ./src/initialConditions/initialConditions.C

./obj/collide41_helper.o : ./src/collide/collide41_helper.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/collide41_helper.o  ./src/collide/collide41_helper.C

./obj/collide41.o : ./src/collide/collide41.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/collide41.o  ./src/collide/collide41.C

./obj/collide41_SIMD.o : ./src/collide/collide41_SIMD.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/collide41_SIMD.o  ./src/collide/collide41_SIMD.C

./obj/send_recv_41.o : ./src/communication/send_recv_41.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/send_recv_41.o  ./src/communication/send_recv_41.C

./obj/communication41.o : ./src/communication/communication41.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/communication41.o  ./src/communication/communication41.C

./obj/partial_send_recv_41.o : ./src/communication/partial_send_recv_41.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/partial_send_recv_41.o  ./src/communication/partial_send_recv_41.C

./obj/partialCommunication41.o : ./src/communication/partialCommunication41.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/partialCommunication41.o  ./src/communication/partialCommunication41.C
	
./obj/ioStreamGrid.o : ./src/communication/ioStreamGrid.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/ioStreamGrid.o  ./src/communication/ioStreamGrid.C

./obj/boundaryCondition.o : ./src/boundaryConditions/boundaryCondition.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/boundaryCondition.o  ./src/boundaryConditions/boundaryCondition.C

./obj/inletOutlet.o : ./src/boundaryConditions/inletOutlet.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/inletOutlet.o  ./src/boundaryConditions/inletOutlet.C

./obj/advection41.o : ./src/advection/advection41.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/advection41.o  ./src/advection/advection41.C

./obj/bounceBack41_withForce.o : ./src/boundaryConditions/bounceback/bounceBack41_withForce.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/bounceBack41_withForce.o  ./src/boundaryConditions/bounceback/bounceBack41_withForce.C

./obj/diffuseBounceBack41_withForce.o : ./src/boundaryConditions/bounceback/diffuseBounceBack41_withForce.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/diffuseBounceBack41_withForce.o  ./src/boundaryConditions/bounceback/diffuseBounceBack41_withForce.C

./obj/pvts.o : ./src/io/pvts.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/pvts.o  ./src/io/pvts.C

./obj/restart.o : ./src/io/restart.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/restart.o  ./src/io/restart.C
	
./obj/perlinNoise.o : ./src/utilities/perlinNoise.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/perlinNoise.o  ./src/utilities/perlinNoise.C

./obj/noiseFunctions.o : ./src/utilities/noiseFunctions.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/noiseFunctions.o   ./src/utilities/noiseFunctions.C

./obj/marker_list.o : ./src/geometry/marker_list.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/marker_list.o  ./src/geometry/marker_list.C

./obj/bounceback_list.o : ./src/boundaryConditions/bounceback/bounceback_list.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/bounceback_list.o ./src/boundaryConditions/bounceback/bounceback_list.C

./obj/diffuse41.o : ./src/boundaryConditions/bounceback/diffuse41.C
	$(CC) $(CFLAGS) -c $(INC)  -o ./obj/diffuse41.o ./src/boundaryConditions/bounceback/diffuse41.C

clean:
	rm -f job* nodes*

