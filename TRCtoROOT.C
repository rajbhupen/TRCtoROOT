/*

Name:
TRCtoROOT.C

PURPOSE:
Code to read binary data from .trc file and store information in branch and also save waveform as hist.

COMPILATION:
$ ./TRCtoROOT 4 30000

INPUTS:
log file containing list of .trc file names + .trc files

SIDE EFFECTS:

RESTRICTIONS:
- Need to take care when COM_TYPE is 0 in this case voltage is in int8_t.
- Also if COM_ORDER is 0 we need to do swapping since MSB is stored first.
(Above variables might depend on oscilloscope type/series)
 
REFRENCES:


*/


//#define DEBUG
#include <iostream>
#include <cstdio>
#include <cstring>  // for memset
#include <iomanip>
#include <string>
#include "TFile.h"
#include "TTree.h"
#include <TMath.h>
#include "TF1.h"
#include "TH1F.h"
#include "TH1D.h"
#include "TDatime.h"
#include "TTimeStamp.h"


uint16_t swap16(uint16_t x) { return (x ) | (x ); }
uint32_t swap32(uint32_t x) { return (x ) | (x ); }

float tenp3 = 1.e3;
double tenp9 = 1.e9;


typedef struct {
  double seconds; //8 bytes
  char minutes;// 1 byte
  char hours;//1 byte
  char days;//1 byte
  char months;//1 byte
  int16_t year;//2 byte
  int16_t dummy;//2 byte
} TRIGGER_TIME;//total 16 byte

typedef struct {
    double trigger_time;
    double trigger_offset;
}TRIGTIMEENTRY;

double ConvertToEpoch(const TRIGGER_TIME &tt) {
    // Extract integer seconds from double
    int sec_int = static_cast<int>(tt.seconds);
    double sec_frac = tt.seconds - sec_int;

    // Construct ROOT TDatime (integer second precision)
    TDatime dt(int(tt.year), int(tt.months), int(tt.days),
               int(tt.hours), int(tt.minutes), sec_int);

    // Convert to epoch seconds
    TTimeStamp ts(dt.GetYear(), dt.GetMonth(), dt.GetDay(),
                  dt.GetHour(), dt.GetMinute(), dt.GetSecond(),
                  0, true);  // UTC

    // Add fractional part
    return ts.AsDouble() + sec_frac;
}


#pragma pack(push,1)   // pack struct with 1-byte alignment
typedef struct {

  char unknown[11]; //#9000001350
  char     DESCRIPTOR_NAME[16];   // 0-15 : "WAVEDESC"
  char     TEMPLATE_NAME[16];     // 16-31 : Template name
  int16_t  COM_TYPE;             // 32-33 : Data format: 0=byte, 1=word
  int16_t  COM_ORDER;            // 34-35 : Data order: 0=Hi First, 1=Lo First
  
  int32_t  WAVE_DESC_LENGTH;      // 36-39 : Length of WAVEDESC block
  int32_t  USER_TEXT_LENGTH;      // 40-43 : Length of USERTEXT block
  int32_t  RES_DESC1;             // 44-47 : Reserved
  int32_t  TRIG_TIME_ARRAY;       // 48-51 : Length of TRIGTIME array
  int32_t  RIS_TIME_ARRAY;        // 52-55 : Length of RISTIME array
  int32_t  RES_ARRAY_1;           // 56-59 : Reserved
  int32_t  WAVE_ARRAY_1;          // 60-63 : First data array length
  int32_t  WAVE_ARRAY_2;          // 64-67 : Second data array length
  int32_t  RES_ARRAY_2;           // 68-71 : Reserved
  int32_t  RES_ARRAY_3;           // 72-75 : Reserved
  char     INSTRUMENT_NAME[16];   // 76-91 : Instrument name
  uint32_t INSTRUMENT_NUMBER;     // 92-95 : Instrument number (unsigned long)
  char     TRACE_LABEL[16];       // 96-111 : Waveform identifier
  int32_t  RESERVED_DATA_COUNT;   // 111-115 : Reserved  
  int32_t  WAVE_ARRAY_COUNT;//Number of data points in a data array. If there are two arrays (e.g., FFT or Extrema waveform), this number applies to each array separately 
  int32_t  POINTS_PER_SCREEN;//Nominal number of data points on the screen
  int32_t  FIRST_VALID;//Number of points to skip before first good point. FIRST_VALID_POINT=0 for normal waveforms.
  int32_t  LAST_VALID;// Index of last good data point in record before padding (blanking) was started. LAST_VALID_POINT = WAVE_ARRAY_COUNT -1 except for aborted Sequence and Roll Mode acquisitions.
  int32_t  FIRST_POINT;//Indicates the data offset relative to the beginning of the trace buffer
  int32_t  SPARSING_FACTOR;//Indicates the sparsing into data block
  int32_t  SEGMENT_NO;//For Sequence waveforms, index of the segment
  int32_t  SUBARRAY_COUNT;//For Sequence waveforms, acquired segment count, between 0 and NOM_SUBARRAY_COUNT
  int32_t  SWEEPS_PER_ACQ;//For Average or Extrema waveforms, number of sweeps accumulated, else 1
  int16_t  POINTS_PER_PAIR;//For Peak Dectect waveforms (which always include data points in DATA_ARRAY_1 and min/max pairs in DATA_ARRAY_2), the number of data points for each min/max pair
  int16_t  PAIR_OFFSET;//For Peak Dectect waveforms, the number of data points by which the first min/max pair in DATA_ARRAY_2 is offset relative to the first data value in DATA_ARRAY_1
  float    VERTICAL_GAIN;//Total gain of waveform, units per lsb
  float    VERTICAL_OFFSET;//Total vertical offset of waveform. To get floating values from raw data: VERTICAL_GAIN * data - VERTICAL_OFFSET
  float    MAX_VALUE;//Maximum allowed value; corresponds to the upper edge of the grid
  float    MIN_VALUE;//Minimum allowed value; corresponds to the lower edge of the grid
  int16_t  NOMINAL_BITS;//Intrinsic precision of the observation
  int16_t  NOM_SUBARRAY_COUNT;//For Sequence waveforms, nominal segment count, else 1
  float   HORIZONTAL_INTERVAL;//Sampling interval, the nominal time between successive points in the data
  double   HORIZONTAL_OFFSET;//Trigger offset in time domain for zero'th sweep of trigger, measured as seconds from trigger to zero'th data point (i.e., actual trigger delay
  double   PIXEL_OFFSET;//Time from trigger to zero'th pixel of display segment in time domain, measured in seconds (i.e., nominal trigger delay)
  char     VERTUNIT[48];//Vertical axis unit
  char     HORTUNIT[48];//Horizontal axis unit
  float    HORIZ_UNCERTAINTY;//Uncertainty from one acquisition to the next, of the horizontal offset in seconds

  TRIGGER_TIME trig;//Time of Trigger
  
  float ACQ_DURATION;//Duration of the acquisition (in sec) for multi-trigger waveforms (e.g., Sequence, RIS and Average)
  int16_t CA_RECORD_TYPE;//Type of waveform
  int16_t PROCESSING_DONE;//Indication of any processing done. 0 = no processing; 1 = fir filter; 2 = interpolated; 3 = sparsed; 4 = autoscaled; 5 = no result; 6 = rolling; 7 = cumulative.
  int16_t RESERVEDS;//
  int16_t RIS_SWEEPS;//For RIS acquisitions, number of sweeps from which waveform is calculated, else 1
  int16_t TIME_BASE;//Enumerated time/div
  int16_t VERTICAL_COUPLING;// Enumerated channel coupling value
  float PROBE_ATTENUATION;// Probe attenuation value
  int16_t FIXED_VERTICAL_GAIN;//Enumerated vertical gain
  int16_t BAND_WIDTH_LIMIT;
  float VERTICAL_VERNIER;//
  float ACQ_VERTICAL_OFFSET;//
  int16_t WAVE_SOURCE;//Waveform source input
  
} THEADER;

void PrintHeader(THEADER thh){
	// Print all fields
	printf("Unknown            : ");
	for(int i=0;i<11;i++) printf("%c", thh.unknown[i]);
	printf("\n");
	
	printf("DESCRIPTOR_NAME    : %s\n", thh.DESCRIPTOR_NAME);
	printf("TEMPLATE_NAME      : %s\n", thh.TEMPLATE_NAME);
	
	printf("COMM_TYPE  : %d\n", thh.COM_TYPE);
	printf("COMM_ORDER : %d\n", thh.COM_ORDER);
	
	printf("WAVE_DESC_LENGTH   : %d\n", thh.WAVE_DESC_LENGTH);
	printf("USER_TEXT_LENGTH   : %d\n", thh.USER_TEXT_LENGTH);
	printf("RES_DESC1          : %d\n", thh.RES_DESC1);
	printf("TRIG_TIME_ARRAY    : %d\n", thh.TRIG_TIME_ARRAY);
	printf("RIS_TIME_ARRAY     : %d\n", thh.RIS_TIME_ARRAY);
	printf("RES_ARRAY_1        : %d\n", thh.RES_ARRAY_1);
	printf("WAVE_ARRAY_1       : %d\n", thh.WAVE_ARRAY_1);
	printf("WAVE_ARRAY_2       : %d\n", thh.WAVE_ARRAY_2);
	printf("RES_ARRAY_2        : %d\n", thh.RES_ARRAY_2);
	printf("RES_ARRAY_3        : %d\n", thh.RES_ARRAY_3);

	printf("INSTRUMENT_NAME    : %s\n", thh.INSTRUMENT_NAME);
	printf("INSTRUMENT_NUMBER  : %d\n", thh.INSTRUMENT_NUMBER);
	printf("TRACE_LABEL        : %s\n", thh.TRACE_LABEL);
	printf("RESERVED_DATA_COUNT: %d\n", thh.RESERVED_DATA_COUNT);

	printf("WAVE_ARRAY_COUNT   : %d\n", thh.WAVE_ARRAY_COUNT);
	printf("POINTS_PER_SCREEN  : %d\n", thh.POINTS_PER_SCREEN);
	printf("FIRST_VALID        : %d\n", thh.FIRST_VALID);
	printf("LAST_VALID         : %d\n", thh.LAST_VALID);
	printf("FIRST_POINT        : %d\n", thh.FIRST_POINT);
	printf("SPARSING_FACTOR    : %d\n", thh.SPARSING_FACTOR);
	printf("SEGMENT_NO         : %d\n", thh.SEGMENT_NO);
	printf("SUBARRAY_COUNT     : %d\n", thh.SUBARRAY_COUNT);
	printf("SWEEPS_PER_ACQ     : %d\n", thh.SWEEPS_PER_ACQ);
	printf("POINTS_PER_PAIR    : %d\n", thh.POINTS_PER_PAIR);
	printf("PAIR_OFFSET        : %d\n", thh.PAIR_OFFSET);
	printf("VERTICAL_GAIN      : %f\n", thh.VERTICAL_GAIN);
	printf("VERTICAL_OFFSET    : %f\n", thh.VERTICAL_OFFSET);
	printf("MAX_VALUE          : %f\n", thh.MAX_VALUE);
	printf("MIN_VALUE          : %f\n", thh.MIN_VALUE);
	printf("NOMINAL_BITS       : %X\n", thh.NOMINAL_BITS);
	printf("NOM_SUBARRAY_COUNT : %X\n", thh.NOM_SUBARRAY_COUNT);
	printf("HORIZONTAL_INTERVAL: %e\n", thh.HORIZONTAL_INTERVAL);
	printf("HORIZONTAL_OFFSET  : %e\n", thh.HORIZONTAL_OFFSET);
	printf("PIXEL_OFFSET       : %e\n", thh.PIXEL_OFFSET);
	printf("VERTUNIT           : %s\n", thh.VERTUNIT);
	printf("HORTUNIT           : %s\n", thh.HORTUNIT);
	printf("HORIZ_UNCERTAINTY  : %e\n", thh.HORIZ_UNCERTAINTY);


	printf("Trigger seconds : %.12e\n", thh.trig.seconds);
	printf("Trigger minutes : %d\n", thh.trig.minutes);
	printf("Trigger hours   : %d\n", thh.trig.hours);
	printf("Trigger days    : %d\n", thh.trig.days);
	printf("Trigger months  : %d\n", thh.trig.months);
	printf("Trigger year    : %d\n", thh.trig.year);
	printf("Trigger dummy   : %d\n", thh.trig.dummy);
    
	printf("\nACQ_DURATION     : %f\n", thh.ACQ_DURATION);

	printf("CA_RECORD_TYPE     : %d\n", thh.CA_RECORD_TYPE);
      
	printf("PROCESSING_DONE    : %d\n", thh.PROCESSING_DONE);

	printf("RIS_SWEEPS         : %d\n", thh.RIS_SWEEPS);
	printf("TIME_BASE          : %d\n", thh.TIME_BASE);


	printf("VERTICAL_COUPLING  : %d\n", thh.VERTICAL_COUPLING);
    
	printf("PROBE_ATTENUATION  : %f\n", thh.PROBE_ATTENUATION);
	printf("FIXED_VERTICAL_GAIN : %d\n", thh.FIXED_VERTICAL_GAIN);
    
	printf("BAND_WIDTH_LIMIT : %d\n", thh.BAND_WIDTH_LIMIT);
	printf("VERTICAL_VERNIER : %f\n", thh.VERTICAL_VERNIER);
	printf("ACQ_VERTICAL_OFFSET : %f\n", thh.ACQ_VERTICAL_OFFSET);
	printf("WAVE_SOURCE : %d\n", thh.WAVE_SOURCE);

}

#pragma pack(pop) // restore packing

using namespace std;

int main(int argc, char** argv) {

  
  char* foldername = "20250826_led_on_100hz_led10";
  char infile[200];
  char name[200];

  TString CA_RECORD_TYPE_LABELS[10] = {
    "single_sweep",
    "interleaved",
    "histogram",
    "graph",
    "filter_coefficient",
    "complex",
    "extrema",
    "sequence_obsolete",
    "centered_RIS",
    "peak_detect"
  };

  std::vector<TString> _CA_RECORD_TYPE_STR;
  
  TString PROCESSING_DONE_LABELS[8] = {
    "no_processing",
    "fir_filter",
    "interpolated",
    "sparsed",
    "autoscaled",
    "no_result",
    "rolling",
    "cumulative"   
  };

  std::vector<TString> _PROCESSING_DONE_STR;
  
  TString TIME_BASE_LABELS[48] = {
    "1 ps/div", "2 ps/div", "5 ps/div", "10 ps/div", "20 ps/div",
    "50 ps/div", "100 ps/div", "200 ps/div", "500 ps/div",
    "1 ns/div", "2 ns/div", "5 ns/div", "10 ns/div", "20 ns/div",
    "50 ns/div", "100 ns/div", "200 ns/div", "500 ns/div",
    "1 us/div", "2 us/div", "5 us/div", "10 us/div", "20 us/div",
    "50 us/div", "100 us/div", "200 us/div", "500 us/div",
    "1 ms/div", "2 ms/div", "5 ms/div", "10 ms/div", "20 ms/div",
    "50 ms/div", "100 ms/div", "200 ms/div", "500 ms/div",
    "1 s/div", "2 s/div", "5 s/div", "10 s/div", "20 s/div",
    "50 s/div", "100 s/div", "200 s/div", "500 s/div",
    "1 ks/div", "2 ks/div", "5 ks/div"};
  //"EXTERNAL"  // at index 100
  //};
  std::vector<TString> _TIME_BASE_STR;


  TString VERT_COUPLING_LABELS[5] = {"DC_50_Ohms","ground","DC_1M_Ohms","ground","AC_1M_Ohms"};
  TString BANDWIDTH_LIMIT_LABELS[2] = {"off","on"};
  TString WAVE_SOURCE_LABELS[4] = {"CHANNEL_1","CHANNEL_2","CHANNEL_3","CHANNEL_4"};//,"UNKOWN"};//_9 for unkown


  std::vector<TString> _VERT_COUPLING_STR;
  std::vector<TString> _BANDWIDTH_LIMIT_STR;
  std::vector<TString> _WAVE_SOURCE_STR;

  
  TString FIXED_VERT_GAIN_LABELS[28] = {
    "1 µV/div", "2 µV/div", "5 µV/div", "10 µV/div", "20 µV/div",
    "50 µV/div", "100 µV/div", "200 µV/div", "500 µV/div",
    "1 mV/div", "2 mV/div", "5 mV/div", "10 mV/div", "20 mV/div",
    "50 mV/div", "100 mV/div", "200 mV/div", "500 mV/div",
    "1 V/div", "2 V/div", "5 V/div", "10 V/div", "20 V/div",
    "50 V/div", "100 V/div", "200 V/div", "500 V/div",
    "1 kV/div"
};
  std::vector<TString> _FIXED_VERT_GAIN_STR;
   

  //Branch Variables

  static const unsigned int nchnmx=4;

  UInt_t nchn = atoi(argv[1]);
  UInt_t nevt = atoi(argv[2]);
  UInt_t ievt;
  std::vector<TString> _DESCRIPTOR_NAME; 
  std::vector<TString> _TEMPLATE_NAME;    
  int16_t  _COM_TYPE[nchnmx];            
  int16_t  _COM_ORDER[nchnmx];           
  
  int32_t  _WAVE_DESC_LENGTH[nchnmx];      
  int32_t  _USER_TEXT_LENGTH[nchnmx];      
  int32_t  _RES_DESC1[nchnmx];             
  int32_t  _TRIG_TIME_ARRAY[nchnmx];       
  int32_t  _RIS_TIME_ARRAY[nchnmx];        
  int32_t  _RES_ARRAY_1[nchnmx];           
  int32_t  _WAVE_ARRAY_1[nchnmx];          
  int32_t  _WAVE_ARRAY_2[nchnmx];          
  int32_t  _RES_ARRAY_2[nchnmx];           
  int32_t  _RES_ARRAY_3[nchnmx];           
  std::vector<TString> _INSTRUMENT_NAME;   
  uint32_t _INSTRUMENT_NUMBER[nchnmx];     
  std::vector<TString> _TRACE_LABEL;       
  int32_t  _RESERVED_DATA_COUNT[nchnmx];     
  int32_t  _WAVE_ARRAY_COUNT[nchnmx];
  int32_t  _POINTS_PER_SCREEN[nchnmx];
  int32_t  _FIRST_VALID[nchnmx];
  int32_t  _LAST_VALID[nchnmx];
  int32_t  _FIRST_POINT[nchnmx];
  int32_t  _SPARSING_FACTOR[nchnmx];
  int32_t  _SEGMENT_NO[nchnmx];
  int32_t  _SUBARRAY_COUNT[nchnmx];
  int32_t  _SWEEPS_PER_ACQ[nchnmx];
  int16_t  _POINTS_PER_PAIR[nchnmx];
  int16_t  _PAIR_OFFSET[nchnmx];
  float    _VERTICAL_GAIN[nchnmx];
  float    _VERTICAL_OFFSET[nchnmx];
  float    _MAX_VALUE[nchnmx];
  float    _MIN_VALUE[nchnmx];
  int16_t  _NOMINAL_BITS[nchnmx];
  int16_t  _NOM_SUBARRAY_COUNT[nchnmx];
  float   _HORIZONTAL_INTERVAL[nchnmx];
  double   _HORIZONTAL_OFFSET[nchnmx];
  double   _PIXEL_OFFSET[nchnmx];
  std::vector<TString> _VERTUNIT;
  std::vector<TString> _HORTUNIT;
  float    _HORIZ_UNCERTAINTY[nchnmx];

  //TRIGGER_TIME trig;
  Double_t epoch_time[nchnmx];

  float _ACQ_DURATION[nchnmx];
  int16_t _CA_RECORD_TYPE[nchnmx];
  int16_t _PROCESSING_DONE[nchnmx];
  int16_t _RESERVEDS[nchnmx];
  int16_t _RIS_SWEEPS[nchnmx];
  int16_t _TIME_BASE[nchnmx];
  int16_t _VERTICAL_COUPLING[nchnmx];
  float _PROBE_ATTENUATION[nchnmx];
  int16_t _FIXED_VERTICAL_GAIN[nchnmx];
  int16_t _BAND_WIDTH_LIMIT[nchnmx];
  float _VERTICAL_VERNIER[nchnmx];
  float _ACQ_VERTICAL_OFFSET[nchnmx];
  int16_t _WAVE_SOURCE[nchnmx];
  

  
  TFile* fileOut = new TFile(Form("%s.root",foldername), "RECREATE");
  TTree* tree = new TTree("t", "Oscilloscope Waveform");


  // Branch for every field in THEADER
  tree->Branch("ievt",&ievt,"ievt/i");
  tree->Branch("nchn",&nchn,"nchn/i");
  //tree->Branch("unknown", _unknown, "unknown[nchn][11]/C");
  tree->Branch("DESCRIPTOR_NAME", &_DESCRIPTOR_NAME);
  tree->Branch("TEMPLATE_NAME", &_TEMPLATE_NAME);
  tree->Branch("COM_TYPE", _COM_TYPE, "COM_TYPE[nchn]/S");
  tree->Branch("COM_ORDER", _COM_ORDER, "COM_ORDER[nchn]/S");

  tree->Branch("WAVE_DESC_LENGTH", _WAVE_DESC_LENGTH, "WAVE_DESC_LENGTH[nchn]/I");
  tree->Branch("USER_TEXT_LENGTH", _USER_TEXT_LENGTH, "USER_TEXT_LENGTH[nchn]/I");
  //tree->Branch("RES_DESC1", _RES_DESC1, "RES_DESC1[nchn]/I"); Donot save reserved ones
  tree->Branch("TRIG_TIME_ARRAY", _TRIG_TIME_ARRAY, "TRIG_TIME_ARRAY[nchn]/I");
  tree->Branch("RIS_TIME_ARRAY", _RIS_TIME_ARRAY, "RIS_TIME_ARRAY[nchn]/I");
  //tree->Branch("RES_ARRAY_1", _RES_ARRAY_1, "RES_ARRAY_1[nchn]/I");
  tree->Branch("WAVE_ARRAY_1", _WAVE_ARRAY_1, "WAVE_ARRAY_1[nchn]/I");
  tree->Branch("WAVE_ARRAY_2", _WAVE_ARRAY_2, "WAVE_ARRAY_2[nchn]/I");
  //tree->Branch("RES_ARRAY_2", _RES_ARRAY_2, "RES_ARRAY_2[nchn]/I");
  //tree->Branch("RES_ARRAY_3", _RES_ARRAY_3, "RES_ARRAY_3[nchn]/I");

  tree->Branch("INSTRUMENT_NAME", &_INSTRUMENT_NAME);
  tree->Branch("INSTRUMENT_NUMBER", _INSTRUMENT_NUMBER, "INSTRUMENT_NUMBER[nchn]/i");
  tree->Branch("TRACE_LABEL", &_TRACE_LABEL);
  //tree->Branch("RESERVED_DATA_COUNT", _RESERVED_DATA_COUNT, "RESERVED_DATA_COUNT[nchn]/I");

  tree->Branch("WAVE_ARRAY_COUNT", _WAVE_ARRAY_COUNT, "WAVE_ARRAY_COUNT[nchn]/I");
  tree->Branch("POINTS_PER_SCREEN", _POINTS_PER_SCREEN, "POINTS_PER_SCREEN[nchn]/I");
  tree->Branch("FIRST_VALID", _FIRST_VALID, "FIRST_VALID[nchn]/I");
  tree->Branch("LAST_VALID", _LAST_VALID, "LAST_VALID[nchn]/I");
  tree->Branch("FIRST_POINT", _FIRST_POINT, "FIRST_POINT[nchn]/I");
  tree->Branch("SPARSING_FACTOR", _SPARSING_FACTOR, "SPARSING_FACTOR[nchn]/I");
  tree->Branch("SEGMENT_NO", _SEGMENT_NO, "SEGMENT_NO[nchn]/I");
  tree->Branch("SUBARRAY_COUNT", _SUBARRAY_COUNT, "SUBARRAY_COUNT[nchn]/I");
  tree->Branch("SWEEPS_PER_ACQ", _SWEEPS_PER_ACQ, "SWEEPS_PER_ACQ[nchn]/I");
  tree->Branch("POINTS_PER_PAIR", _POINTS_PER_PAIR, "POINTS_PER_PAIR[nchn]/S");
  tree->Branch("PAIR_OFFSET", _PAIR_OFFSET, "PAIR_OFFSET[nchn]/S");

  tree->Branch("VERTICAL_GAIN", _VERTICAL_GAIN, "VERTICAL_GAIN[nchn]/F");
  tree->Branch("VERTICAL_OFFSET", _VERTICAL_OFFSET, "VERTICAL_OFFSET[nchn]/F");
  tree->Branch("MAX_VALUE", _MAX_VALUE, "MAX_VALUE[nchn]/F");
  tree->Branch("MIN_VALUE", _MIN_VALUE, "MIN_VALUE[nchn]/F");

  tree->Branch("NOMINAL_BITS", _NOMINAL_BITS, "NOMINAL_BITS[nchn]/S");
  tree->Branch("NOM_SUBARRAY_COUNT", _NOM_SUBARRAY_COUNT, "NOM_SUBARRAY_COUNT[nchn]/S");

  tree->Branch("HORIZONTAL_INTERVAL", _HORIZONTAL_INTERVAL, "HORIZONTAL_INTERVAL[nchn]/F");
  tree->Branch("HORIZONTAL_OFFSET", _HORIZONTAL_OFFSET, "HORIZONTAL_OFFSET[nchn]/D");
  tree->Branch("PIXEL_OFFSET", _PIXEL_OFFSET, "PIXEL_OFFSET[nchn]/D");

  tree->Branch("VERTUNIT", &_VERTUNIT);
  tree->Branch("HORTUNIT", &_HORTUNIT);
  tree->Branch("HORIZ_UNCERTAINTY", _HORIZ_UNCERTAINTY, "HORIZ_UNCERTAINTY[nchn]/F");

  tree->Branch("trig_epoch_time", &epoch_time, "trig_epoch_time[nchn]/D");
  ////tree->Branch("trig_time_seconds", _trig.seconds, "trig_time_seconds[nchn]/D");

  tree->Branch("ACQ_DURATION", _ACQ_DURATION, "ACQ_DURATION[nchn]/F");
  tree->Branch("CA_RECORD_TYPE", _CA_RECORD_TYPE, "CA_RECORD_TYPE[nchn]/S");
  tree->Branch("CA_RECORD_TYPE_STR", &_CA_RECORD_TYPE_STR);

  tree->Branch("PROCESSING_DONE", _PROCESSING_DONE, "PROCESSING_DONE[nchn]/S");
  tree->Branch("PROCESSING_DONE_STR", &_PROCESSING_DONE_STR);

  //tree->Branch("RESERVEDS", _RESERVEDS, "RESERVEDS[nchn]/S");
  tree->Branch("RIS_SWEEPS", _RIS_SWEEPS, "RIS_SWEEPS[nchn]/S");
  tree->Branch("TIME_BASE", _TIME_BASE, "TIME_BASE[nchn]/S");
  tree->Branch("TIME_BASE_STR", &_TIME_BASE_STR);

  tree->Branch("VERTICAL_COUPLING", _VERTICAL_COUPLING, "VERTICAL_COUPLING[nchn]/S");
  tree->Branch("VERTICAL_COUPLING_STR", &_VERT_COUPLING_STR);


  tree->Branch("PROBE_ATTENUATION", _PROBE_ATTENUATION, "PROBE_ATTENUATION[nchn]/F");
  tree->Branch("FIXED_VERTICAL_GAIN", _FIXED_VERTICAL_GAIN, "FIXED_VERTICAL_GAIN[nchn]/S");
  tree->Branch("FIXED_VERTICAL_GAIN_STR", &_FIXED_VERT_GAIN_STR);


  tree->Branch("BAND_WIDTH_LIMIT", _BAND_WIDTH_LIMIT, "BAND_WIDTH_LIMIT[nchn]/S");
  tree->Branch("BAND_WIDTH_LIMIT_STR", &_BANDWIDTH_LIMIT_STR);


  tree->Branch("VERTICAL_VERNIER", _VERTICAL_VERNIER, "VERTICAL_VERNIER[nchn]/F");
  tree->Branch("ACQ_VERTICAL_OFFSET", _ACQ_VERTICAL_OFFSET, "ACQ_VERTICAL_OFFSET[nchn]/F");
  tree->Branch("WAVE_SOURCE", _WAVE_SOURCE, "WAVE_SOURCE[nchn]/S");
  tree->Branch("WAVE_SOURCE_STR", &_WAVE_SOURCE_STR);



  for(Int_t iev = 0;iev<nevt;iev++ ){
    if(iev%10000==0)cout<<"Processing " << iev <<" Event... "<<endl;
    ievt = iev;
    
    TH1F* chnl_raw[nchnmx];

    _CA_RECORD_TYPE_STR.clear();
    _PROCESSING_DONE_STR.clear();
    _TIME_BASE_STR.clear();
    _VERT_COUPLING_STR.clear();
    _BANDWIDTH_LIMIT_STR.clear();
    _WAVE_SOURCE_STR.clear();
    _FIXED_VERT_GAIN_STR.clear();
    _DESCRIPTOR_NAME.clear();
    _TEMPLATE_NAME.clear();
    _INSTRUMENT_NAME.clear();
    _TRACE_LABEL.clear();
    _VERTUNIT.clear();
    _HORTUNIT.clear();
    
    for(Int_t ich=0;ich<nchn;ich++){
      
      sprintf(infile, "%s/C%i--pmt--%05i.trc", foldername,ich+1, iev);  
      
      THEADER th;

      FILE *f = fopen(infile, "rb");
      if (f == NULL) {
        printf("Cannot find file '%s'\n", infile);
        //return 1;
	break;
      } 
      
      fread(&th, sizeof(th), 1, f);
      

      
      _DESCRIPTOR_NAME.push_back(th.DESCRIPTOR_NAME);
      _TEMPLATE_NAME.push_back(th.TEMPLATE_NAME);
      _COM_TYPE[ich] =  th.COM_TYPE;            
      _COM_ORDER[ich] = th.COM_ORDER;           
  
      _WAVE_DESC_LENGTH[ich] = th.WAVE_DESC_LENGTH;      
      _USER_TEXT_LENGTH[ich] = th.USER_TEXT_LENGTH;      
      //_RES_DESC1[ich] = th.RES_DESC1;             
      _TRIG_TIME_ARRAY[ich] = th.TRIG_TIME_ARRAY;       
      _RIS_TIME_ARRAY[ich] = th.RIS_TIME_ARRAY;        
      //_RES_ARRAY_1[ich] = th.RES_ARRAY_1;           
      _WAVE_ARRAY_1[ich] = th.WAVE_ARRAY_1;          
      _WAVE_ARRAY_2[ich] = th.WAVE_ARRAY_2;          
      //_RES_ARRAY_2[ich] = th.RES_ARRAY_2;           
      //_RES_ARRAY_3[ich] = th.RES_ARRAY_3;           

      _INSTRUMENT_NAME.push_back(th.INSTRUMENT_NAME);
      _INSTRUMENT_NUMBER[ich] = th.INSTRUMENT_NUMBER;     
      _TRACE_LABEL.push_back(th.TRACE_LABEL);
      //_RESERVED_DATA_COUNT[ich] = th.RESERVED_DATA_COUNT;     
      _WAVE_ARRAY_COUNT[ich] = th.WAVE_ARRAY_COUNT;
      _POINTS_PER_SCREEN[ich] = th.POINTS_PER_SCREEN;
      _FIRST_VALID[ich] = th.FIRST_VALID;
      _LAST_VALID[ich] = th.LAST_VALID;
      _FIRST_POINT[ich] = th.FIRST_POINT;
      _SPARSING_FACTOR[ich] = th.SPARSING_FACTOR;
      _SEGMENT_NO[ich] = th.SEGMENT_NO;
      _SUBARRAY_COUNT[ich] = th.SUBARRAY_COUNT;
      _SWEEPS_PER_ACQ[ich] = th.SWEEPS_PER_ACQ;
      _POINTS_PER_PAIR[ich] = th.POINTS_PER_PAIR;
      _PAIR_OFFSET[ich] = th.PAIR_OFFSET;
      _VERTICAL_GAIN[ich] = th.VERTICAL_GAIN;
      _VERTICAL_OFFSET[ich] = th.VERTICAL_OFFSET;
      _MAX_VALUE[ich] = th.MAX_VALUE;
      _MIN_VALUE[ich] = th.MIN_VALUE;
      _NOMINAL_BITS[ich] = th.NOMINAL_BITS;
      _NOM_SUBARRAY_COUNT[ich] = th.NOM_SUBARRAY_COUNT;
      _HORIZONTAL_INTERVAL[ich] = th.HORIZONTAL_INTERVAL;
      _HORIZONTAL_OFFSET[ich] = th.HORIZONTAL_OFFSET;
      _PIXEL_OFFSET[ich] = th.PIXEL_OFFSET;
      _VERTUNIT.push_back(th.VERTUNIT);
      _HORTUNIT.push_back(th.HORTUNIT);
      _HORIZ_UNCERTAINTY[ich] = th.HORIZ_UNCERTAINTY;

      TRIGGER_TIME trig = th.trig;
      //epoch_time[ich] = th.epoch_time[ich];

      _ACQ_DURATION[ich] = th.ACQ_DURATION;
      _CA_RECORD_TYPE[ich] = th.CA_RECORD_TYPE;
      _PROCESSING_DONE[ich] = th.PROCESSING_DONE;
      //_RESERVEDS[ich] = th.RESERVEDS;
      _RIS_SWEEPS[ich] = th.RIS_SWEEPS;
      _TIME_BASE[ich] = th.TIME_BASE;
      _VERTICAL_COUPLING[ich] = th.VERTICAL_COUPLING;
      _PROBE_ATTENUATION[ich] = th.PROBE_ATTENUATION;
      _FIXED_VERTICAL_GAIN[ich] = th.FIXED_VERTICAL_GAIN;
      _BAND_WIDTH_LIMIT[ich] = th.BAND_WIDTH_LIMIT;
      _VERTICAL_VERNIER[ich] = th.VERTICAL_VERNIER;
      _ACQ_VERTICAL_OFFSET[ich] = th.ACQ_VERTICAL_OFFSET;
      _WAVE_SOURCE[ich] = th.WAVE_SOURCE;
	
      

      epoch_time[ich] = ConvertToEpoch(th.trig);   
      _CA_RECORD_TYPE_STR.push_back(CA_RECORD_TYPE_LABELS[th.CA_RECORD_TYPE]);
      _PROCESSING_DONE_STR.push_back(PROCESSING_DONE_LABELS[th.PROCESSING_DONE]);
      _VERT_COUPLING_STR.push_back(VERT_COUPLING_LABELS[th.VERTICAL_COUPLING]);
      _FIXED_VERT_GAIN_STR.push_back(FIXED_VERT_GAIN_LABELS[th.FIXED_VERTICAL_GAIN]);
      if(th.TIME_BASE == 100)_TIME_BASE_STR.push_back("EXTERNAL");
      else _TIME_BASE_STR.push_back(TIME_BASE_LABELS[th.TIME_BASE]);
      _BANDWIDTH_LIMIT_STR.push_back(BANDWIDTH_LIMIT_LABELS[th.BAND_WIDTH_LIMIT]);
      if(th.WAVE_SOURCE!=9)_WAVE_SOURCE_STR.push_back(WAVE_SOURCE_LABELS[th.WAVE_SOURCE]);
      else _WAVE_SOURCE_STR.push_back("UNKOWN");

      if(iev % 10000 == 0){
	PrintHeader(th);
      }

      
      // USER_TEXT:
      char* USERTEXT = new char[th.USER_TEXT_LENGTH];
      // read from file
      fread(USERTEXT, sizeof(char), th.USER_TEXT_LENGTH, f);
      // use USERTEXT...
      if(iev % 10000 == 0){
	printf("User text: %.*s\n", th.USER_TEXT_LENGTH, USERTEXT);
      }

      TRIGTIMEENTRY* TrigTimeEntry = new TRIGTIMEENTRY[th.TRIG_TIME_ARRAY];
      // read from file
      fread(TrigTimeEntry, sizeof(TRIGTIMEENTRY), th.TRIG_TIME_ARRAY, f);
      if(iev % 10000 == 0){
      for (int i = 0; i < th.TRIG_TIME_ARRAY; ++i) {
	printf("Trigger %d: time = %lf, offset = %lf\n",
	       i,
	       TrigTimeEntry[i].trigger_time,
	       TrigTimeEntry[i].trigger_offset);
      }
      }
    
    // Allocate RISTIME
    double* RISTIME = new double[th.RIS_TIME_ARRAY];
    // Read from file
    fread(RISTIME, sizeof(double), th.RIS_TIME_ARRAY, f);
    // Print
    if(iev % 10000 == 0){
    for (int i = 0; i < th.RIS_TIME_ARRAY; ++i) {
      printf("RISTIME[%d] = %lf\n", i, RISTIME[i]);
    }
    }

    if(th.WAVE_ARRAY_COUNT > 0 && th.COM_TYPE == 1){
      // --- Word format ---
      int16_t* DATA_ARRAY_1 = new int16_t[th.WAVE_ARRAY_COUNT];

      float* waveform = new float[th.WAVE_ARRAY_COUNT];
      double* time = new double[th.WAVE_ARRAY_COUNT];

      fread(DATA_ARRAY_1, sizeof(int16_t), th.WAVE_ARRAY_COUNT, f);
      
      
      for (int ij = 0; ij < th.WAVE_ARRAY_COUNT; ij++) {      
	waveform[ij] = ((th.VERTICAL_GAIN * DATA_ARRAY_1[ij]) - th.VERTICAL_OFFSET) * tenp3;//entirely float
	time[ij] = (th.HORIZONTAL_INTERVAL * (double)ij + th.HORIZONTAL_OFFSET) * tenp9;//these will be bincenters, kept double
	//printf("%.9f\n", DATA_ARRAY_1[ij]) ;	
      }    

      int nbins = th.POINTS_PER_SCREEN;
      double lowbinnEdge = time[th.FIRST_VALID] + double(th.HORIZONTAL_INTERVAL * tenp9) / 2.0;
      double hghbinnEdge = time[th.LAST_VALID] - double(th.HORIZONTAL_INTERVAL * tenp9) / 2.0;

      sprintf(name,"raw_%i_%05i",ich,iev);
      chnl_raw[ich] = new TH1F(name, name, nbins, lowbinnEdge, hghbinnEdge);


      for (int ij = 0; ij < th.WAVE_ARRAY_COUNT; ij++) {// Store 0 and 501 in underflow and overflow
	chnl_raw[ich]->Fill(time[ij], waveform[ij]);
      }


      
      for (int ij = 0; ij < th.WAVE_ARRAY_COUNT; ij++) {      
	
#ifdef DEBUG
	  cout << fixed << setprecision(15)
	       << ij << " "
	       << waveform[ij] << " " << chnl_raw[ich]->GetBinContent(ij)<<" "
	       <<time[ij]<<" "<<chnl_raw[ich]->GetBinCenter(ij)<<endl;
#endif
	  
      }    
     
      

    }

    fclose(f);

    }

    fileOut->cd();
    
    for(Int_t ich=0;ich<nchn;ich++){
      if(chnl_raw[ich]){chnl_raw[ich]->Write();delete chnl_raw[ich];chnl_raw[ich]=0;}    
    }
    
    tree->Fill();
    
  }
  
  tree->Write();  
  fileOut->Close();
  
  
  
  return 0;
}

/*


t->Scan("CA_RECORD_TYPE_STR: PROCESSING_DONE_STR:TIME_BASE_STR:VERTICAL_COUPLING_STR:BANDWIDTH_LIMIT_STR:WAVE_SOURCE_STR:FIXED_VERT_GAIN_STR:DESCRIPTOR_NAME:TEMPLATE_NAME:INSTRUMENT_NAME:_TRACE_LABEL:VERTUNIT:HORTUNIT")


 */
