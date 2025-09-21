ROOT_LIB = 
ROOT_INC = 
TRCtoROOT: TRCtoROOT.C
	g++ -g -Wall -pthread -std=c++17 -m64 $(ROOT_INC) TRCtoROOT.C -o TRCtoROOT $(ROOT_LIB)

TRCtoROOT: TRCtoROOT.C
	g++ -g -Wall -pthread -std=c++17 -m64 $(ROOT_INC) TRCtoROOT.C -o TRCtoROOT $(ROOT_LIB)

clean:
	rm -f  TRCtoROOT TRCtoROOT *.o
