function [Hdr, headerBytes, Check, ScanInfo] = SDOCT_ReadBinHeader(binFile)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer (with Claude Code)
% Date of creation: 26-11-2026
%
% SDOCT_ReadBinHeader
%
% Reads the header of an SD-OCT 1310 nm (octoce-python) raw file and
% replaces MMB_ReadBinHeader / SBM_ReadBinHeader (Twin OCT, LabVIEW text
% header) for this system. File layout ("OCT/OCE raw acquisition" 1.0):
%   bytes 0-7    magic 'OCTOCE1\0'
%   bytes 8-63   uint32/uint64 fields; uint32 at byte 20 = JSON length
%   bytes 64-    UTF-8 JSON metadata
%   data_offset_bytes (65536)  raw uint16 little-endian, C-order with the
%                axes of Hdr.axis_order (last axis = pixel = spectrum)
% Because the payload is C-order, MATLAB reads it with the axes reversed:
%   MB  [pixel x m_repetition x aline x bscan] = [nS x M x nPos x nMer]
%   SBM [pixel x record_aline x frame]         = [nS x R  x N_F]
%   BM  [pixel x aline x m_repetition x bscan]
%
% Outputs:
%   Hdr         : decoded JSON (jsondecode)
%   headerBytes : offset of the raw data
%   Check       : ExpectedBytes, ActualBytes, IsComplete, LostBuffers,
%                 CompleteUnits (outer-axis units fully on disk)
%   ScanInfo    : Twin-compatible fields (samples_in_Aline, Alines_in_Bframe,
%                 Bframes_in_3Dscan, No_3Dscans, scan lengths) + mode
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fid = fopen(binFile, 'r', 'ieee-le');
if fid < 0
    error('SDOCT:File', 'Cannot open %s', binFile);
end
cl = onCleanup(@() fclose(fid));
magic = fread(fid, 8, '*uint8')';
if ~strcmp(char(magic(1:7)), 'OCTOCE1')
    error('SDOCT:Magic', '%s is not an OCTOCE1 file (magic %s)', binFile, char(magic));
end
fseek(fid, 20, 'bof');
nJson = fread(fid, 1, 'uint32');
fseek(fid, 64, 'bof');
J = fread(fid, nJson, '*uint8')';
Hdr = jsondecode(native2unicode(J, 'UTF-8'));

headerBytes = Hdr.raw_storage.data_offset_bytes;
shape = Hdr.planned_shape(:)';           % C-order shape
nBytes = 2;                              % '<u2'
if ~strcmp(Hdr.dtype, '<u2')
    error('SDOCT:Dtype', 'Unexpected dtype %s', Hdr.dtype);
end

d = dir(binFile);
Check = struct();
Check.Shape_C = shape;
Check.ExpectedBytes = headerBytes + nBytes*prod(shape);
Check.ActualBytes = d.bytes;
Check.IsComplete = d.bytes >= Check.ExpectedBytes && strcmp(Hdr.state, 'complete');
Check.CompleteUnits = floor((d.bytes - headerBytes)/(nBytes*prod(shape(2:end))));
Check.LostBuffers = Hdr.integrity.lost_camera_buffers;
Check.CommittedAlines = Hdr.integrity.committed_alines;
Check.ExpectedAlines = Hdr.integrity.expected_alines;

S = Hdr.scan;
ScanInfo = struct();
ScanInfo.mode = S.mode;
ScanInfo.pattern = S.pattern;
ScanInfo.samples_in_Aline = shape(end);
ScanInfo.Hor_scan_length_mm = S.x_length_mm;
ScanInfo.Ver_scan_length_mm = S.y_length_mm;
ScanInfo.line_rate_Hz = Hdr.hardware.effective_line_rate_hz;
ScanInfo.acquisition_datetime = Hdr.created_utc;
switch S.mode
    case 'MB'      % [bscan aline m_rep pixel]
        ScanInfo.Alines_in_Bframe  = shape(3);   % M (time samples per position)
        ScanInfo.Bframes_in_3Dscan = shape(2);   % positions per meridian
        ScanInfo.No_3Dscans        = shape(1);   % meridians
    case 'SBM'     % [frame record_aline pixel]
        ScanInfo.Alines_in_Bframe  = shape(2);   % R
        ScanInfo.Bframes_in_3Dscan = 1;          % C
        ScanInfo.No_3Dscans        = shape(1);   % N_F
    otherwise      % BM raster: [bscan m_rep aline pixel]
        ScanInfo.Alines_in_Bframe  = shape(3);
        ScanInfo.Bframes_in_3Dscan = shape(1);
        ScanInfo.No_3Dscans        = shape(2);
end
end
