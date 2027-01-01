#ifdef __CLING__
#pragma cling optimize(0)
#endif
void h2_towerbackground_times_avgT_vs_course_x()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:23 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-0.3,-4.9375,1.7,1.3125);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetLogy();
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   Double_t xAxis39[201] = {0, 0.75, 1.5, 2.25, 3, 3.75, 4.5, 5.25, 6, 6.75, 7.5, 8.25, 9, 9.75, 10.5, 11.25, 12, 12.75, 13.5, 14.25, 15, 15.75, 16.5, 17.25, 18, 18.75, 19.5, 20.25, 21, 21.75, 22.5, 23.25, 24, 24.75, 25.5, 26.25, 27, 27.75, 28.5, 29.25, 30, 30.75, 31.5, 32.25, 33, 33.75, 34.5, 35.25, 36, 36.75, 37.5, 38.25, 39, 39.75, 40.5, 41.25, 42, 42.75, 43.5, 44.25, 45, 45.75, 46.5, 47.25, 48, 48.75, 49.5, 50.25, 51, 51.75, 52.5, 53.25, 54, 54.75, 55.5, 56.25, 57, 57.75, 58.5, 59.25, 60, 60.75, 61.5, 62.25, 63, 63.75, 64.5, 65.25, 66, 66.75, 67.5, 68.25, 69, 69.75, 70.5, 71.25, 72, 72.75, 73.5, 74.25, 75, 75.75, 76.5, 77.25, 78, 78.75, 79.5, 80.25, 81, 81.75, 82.5, 83.25, 84, 84.75, 85.5, 86.25, 87, 87.75, 88.5, 89.25, 90, 90.75, 91.5, 92.25, 93, 93.75, 94.5, 95.25, 96, 96.75, 97.5, 98.25, 99, 99.75, 100.5, 101.25, 102, 102.75, 103.5, 104.25, 105, 105.75, 106.5, 107.25, 108, 108.75, 109.5, 110.25, 111, 111.75, 112.5, 113.25, 114, 114.75, 115.5, 116.25, 117, 117.75, 118.5, 119.25, 120, 120.75, 121.5, 122.25, 123, 123.75, 124.5, 125.25, 126, 126.75, 127.5, 128.25, 129, 129.75, 130.5, 131.25, 132, 132.75, 133.5, 134.25, 135, 135.75, 136.5, 137.25, 138, 138.75, 139.5, 140.25, 141, 141.75, 142.5, 143.25, 144, 144.75, 145.5, 146.25, 147, 147.75, 148.5, 149.25, 150}; 
   
   TH1D *h1_h2_towerbackground_times_avgT_vs_course_x_0__23 = new TH1D("h1_h2_towerbackground_times_avgT_vs_course_x_0__23","h2_towerbackground_times_avgT_vs_course_x",200, xAxis39);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetBinContent(1,0.1667746);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetBinContent(2,0.8332254);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetBinError(1,0.001298889);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetBinError(2,0.002903277);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetMinimum(0.0001);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetMaximum(10);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetEntries(98852);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetStats(0);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetLineWidth(2);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetMarkerStyle(20);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->SetMarkerSize(1.2);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetXaxis()->SetTitle("E_{T}^{Bkgd}(#eta, #phi) d#eta d#phi [GeV]");
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetXaxis()->SetRange(1,2);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetXaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetXaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetXaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetXaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetXaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetYaxis()->SetTitle("1/N dN/dE_{T}^{Bkgd} [GeV^{-1}]");
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetYaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetYaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetYaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetYaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetYaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetZaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetZaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetZaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetZaxis()->SetTitleOffset(1);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->GetZaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_0__23->Draw("P");
   Double_t xAxis40[201] = {0, 0.75, 1.5, 2.25, 3, 3.75, 4.5, 5.25, 6, 6.75, 7.5, 8.25, 9, 9.75, 10.5, 11.25, 12, 12.75, 13.5, 14.25, 15, 15.75, 16.5, 17.25, 18, 18.75, 19.5, 20.25, 21, 21.75, 22.5, 23.25, 24, 24.75, 25.5, 26.25, 27, 27.75, 28.5, 29.25, 30, 30.75, 31.5, 32.25, 33, 33.75, 34.5, 35.25, 36, 36.75, 37.5, 38.25, 39, 39.75, 40.5, 41.25, 42, 42.75, 43.5, 44.25, 45, 45.75, 46.5, 47.25, 48, 48.75, 49.5, 50.25, 51, 51.75, 52.5, 53.25, 54, 54.75, 55.5, 56.25, 57, 57.75, 58.5, 59.25, 60, 60.75, 61.5, 62.25, 63, 63.75, 64.5, 65.25, 66, 66.75, 67.5, 68.25, 69, 69.75, 70.5, 71.25, 72, 72.75, 73.5, 74.25, 75, 75.75, 76.5, 77.25, 78, 78.75, 79.5, 80.25, 81, 81.75, 82.5, 83.25, 84, 84.75, 85.5, 86.25, 87, 87.75, 88.5, 89.25, 90, 90.75, 91.5, 92.25, 93, 93.75, 94.5, 95.25, 96, 96.75, 97.5, 98.25, 99, 99.75, 100.5, 101.25, 102, 102.75, 103.5, 104.25, 105, 105.75, 106.5, 107.25, 108, 108.75, 109.5, 110.25, 111, 111.75, 112.5, 113.25, 114, 114.75, 115.5, 116.25, 117, 117.75, 118.5, 119.25, 120, 120.75, 121.5, 122.25, 123, 123.75, 124.5, 125.25, 126, 126.75, 127.5, 128.25, 129, 129.75, 130.5, 131.25, 132, 132.75, 133.5, 134.25, 135, 135.75, 136.5, 137.25, 138, 138.75, 139.5, 140.25, 141, 141.75, 142.5, 143.25, 144, 144.75, 145.5, 146.25, 147, 147.75, 148.5, 149.25, 150}; 
   
   TH1D *h1_h2_towerbackground_times_avgT_vs_course_x_1__24 = new TH1D("h1_h2_towerbackground_times_avgT_vs_course_x_1__24","h2_towerbackground_times_avgT_vs_course_x",200, xAxis40);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetBinContent(1,0.9391037);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetBinContent(2,0.06089633);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetBinError(1,0.002915909);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetBinError(2,0.0007425278);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetMinimum(0.0001);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetMaximum(10);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetEntries(110450);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetStats(0);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetLineColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetLineWidth(2);

   ci = TColor::GetColor("#ff0000");
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetMarkerColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetMarkerStyle(21);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->SetMarkerSize(1.2);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetXaxis()->SetTitle("E_{T}^{Bkgd}(#eta, #phi) d#eta d#phi [GeV]");
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetXaxis()->SetRange(1,2);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetXaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetXaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetXaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetXaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetXaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetYaxis()->SetTitle("1/N dN/dE_{T}^{Bkgd} [GeV^{-1}]");
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetYaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetYaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetYaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetYaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetYaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetZaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetZaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetZaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetZaxis()->SetTitleOffset(1);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->GetZaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_1__24->Draw("SAME");
   Double_t xAxis41[201] = {0, 0.75, 1.5, 2.25, 3, 3.75, 4.5, 5.25, 6, 6.75, 7.5, 8.25, 9, 9.75, 10.5, 11.25, 12, 12.75, 13.5, 14.25, 15, 15.75, 16.5, 17.25, 18, 18.75, 19.5, 20.25, 21, 21.75, 22.5, 23.25, 24, 24.75, 25.5, 26.25, 27, 27.75, 28.5, 29.25, 30, 30.75, 31.5, 32.25, 33, 33.75, 34.5, 35.25, 36, 36.75, 37.5, 38.25, 39, 39.75, 40.5, 41.25, 42, 42.75, 43.5, 44.25, 45, 45.75, 46.5, 47.25, 48, 48.75, 49.5, 50.25, 51, 51.75, 52.5, 53.25, 54, 54.75, 55.5, 56.25, 57, 57.75, 58.5, 59.25, 60, 60.75, 61.5, 62.25, 63, 63.75, 64.5, 65.25, 66, 66.75, 67.5, 68.25, 69, 69.75, 70.5, 71.25, 72, 72.75, 73.5, 74.25, 75, 75.75, 76.5, 77.25, 78, 78.75, 79.5, 80.25, 81, 81.75, 82.5, 83.25, 84, 84.75, 85.5, 86.25, 87, 87.75, 88.5, 89.25, 90, 90.75, 91.5, 92.25, 93, 93.75, 94.5, 95.25, 96, 96.75, 97.5, 98.25, 99, 99.75, 100.5, 101.25, 102, 102.75, 103.5, 104.25, 105, 105.75, 106.5, 107.25, 108, 108.75, 109.5, 110.25, 111, 111.75, 112.5, 113.25, 114, 114.75, 115.5, 116.25, 117, 117.75, 118.5, 119.25, 120, 120.75, 121.5, 122.25, 123, 123.75, 124.5, 125.25, 126, 126.75, 127.5, 128.25, 129, 129.75, 130.5, 131.25, 132, 132.75, 133.5, 134.25, 135, 135.75, 136.5, 137.25, 138, 138.75, 139.5, 140.25, 141, 141.75, 142.5, 143.25, 144, 144.75, 145.5, 146.25, 147, 147.75, 148.5, 149.25, 150}; 
   
   TH1D *h1_h2_towerbackground_times_avgT_vs_course_x_2__25 = new TH1D("h1_h2_towerbackground_times_avgT_vs_course_x_2__25","h2_towerbackground_times_avgT_vs_course_x",200, xAxis41);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetBinContent(1,1);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetBinError(1,0.003011597);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetMinimum(0.0001);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetMaximum(10);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetEntries(110257);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetStats(0);

   ci = TColor::GetColor("#0000ff");
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetLineColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetLineWidth(2);

   ci = TColor::GetColor("#0000ff");
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetMarkerColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetMarkerStyle(22);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->SetMarkerSize(1.2);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetXaxis()->SetTitle("E_{T}^{Bkgd}(#eta, #phi) d#eta d#phi [GeV]");
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetXaxis()->SetRange(1,1);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetXaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetXaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetXaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetXaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetXaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetYaxis()->SetTitle("1/N dN/dE_{T}^{Bkgd} [GeV^{-1}]");
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetYaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetYaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetYaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetYaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetYaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetZaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetZaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetZaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetZaxis()->SetTitleOffset(1);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->GetZaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_2__25->Draw("SAME");
   Double_t xAxis42[201] = {0, 0.75, 1.5, 2.25, 3, 3.75, 4.5, 5.25, 6, 6.75, 7.5, 8.25, 9, 9.75, 10.5, 11.25, 12, 12.75, 13.5, 14.25, 15, 15.75, 16.5, 17.25, 18, 18.75, 19.5, 20.25, 21, 21.75, 22.5, 23.25, 24, 24.75, 25.5, 26.25, 27, 27.75, 28.5, 29.25, 30, 30.75, 31.5, 32.25, 33, 33.75, 34.5, 35.25, 36, 36.75, 37.5, 38.25, 39, 39.75, 40.5, 41.25, 42, 42.75, 43.5, 44.25, 45, 45.75, 46.5, 47.25, 48, 48.75, 49.5, 50.25, 51, 51.75, 52.5, 53.25, 54, 54.75, 55.5, 56.25, 57, 57.75, 58.5, 59.25, 60, 60.75, 61.5, 62.25, 63, 63.75, 64.5, 65.25, 66, 66.75, 67.5, 68.25, 69, 69.75, 70.5, 71.25, 72, 72.75, 73.5, 74.25, 75, 75.75, 76.5, 77.25, 78, 78.75, 79.5, 80.25, 81, 81.75, 82.5, 83.25, 84, 84.75, 85.5, 86.25, 87, 87.75, 88.5, 89.25, 90, 90.75, 91.5, 92.25, 93, 93.75, 94.5, 95.25, 96, 96.75, 97.5, 98.25, 99, 99.75, 100.5, 101.25, 102, 102.75, 103.5, 104.25, 105, 105.75, 106.5, 107.25, 108, 108.75, 109.5, 110.25, 111, 111.75, 112.5, 113.25, 114, 114.75, 115.5, 116.25, 117, 117.75, 118.5, 119.25, 120, 120.75, 121.5, 122.25, 123, 123.75, 124.5, 125.25, 126, 126.75, 127.5, 128.25, 129, 129.75, 130.5, 131.25, 132, 132.75, 133.5, 134.25, 135, 135.75, 136.5, 137.25, 138, 138.75, 139.5, 140.25, 141, 141.75, 142.5, 143.25, 144, 144.75, 145.5, 146.25, 147, 147.75, 148.5, 149.25, 150}; 
   
   TH1D *h1_h2_towerbackground_times_avgT_vs_course_x_3__26 = new TH1D("h1_h2_towerbackground_times_avgT_vs_course_x_3__26","h2_towerbackground_times_avgT_vs_course_x",200, xAxis42);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetBinContent(1,1);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetBinError(1,0.003013183);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetMinimum(0.0001);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetMaximum(10);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetEntries(110141);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetStats(0);

   ci = TColor::GetColor("#009900");
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetLineColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetLineWidth(2);

   ci = TColor::GetColor("#009900");
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetMarkerColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetMarkerStyle(23);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->SetMarkerSize(1.2);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetXaxis()->SetTitle("E_{T}^{Bkgd}(#eta, #phi) d#eta d#phi [GeV]");
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetXaxis()->SetRange(1,1);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetXaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetXaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetXaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetXaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetXaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetYaxis()->SetTitle("1/N dN/dE_{T}^{Bkgd} [GeV^{-1}]");
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetYaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetYaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetYaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetYaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetYaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetZaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetZaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetZaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetZaxis()->SetTitleOffset(1);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->GetZaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_3__26->Draw("SAME");
   Double_t xAxis43[201] = {0, 0.75, 1.5, 2.25, 3, 3.75, 4.5, 5.25, 6, 6.75, 7.5, 8.25, 9, 9.75, 10.5, 11.25, 12, 12.75, 13.5, 14.25, 15, 15.75, 16.5, 17.25, 18, 18.75, 19.5, 20.25, 21, 21.75, 22.5, 23.25, 24, 24.75, 25.5, 26.25, 27, 27.75, 28.5, 29.25, 30, 30.75, 31.5, 32.25, 33, 33.75, 34.5, 35.25, 36, 36.75, 37.5, 38.25, 39, 39.75, 40.5, 41.25, 42, 42.75, 43.5, 44.25, 45, 45.75, 46.5, 47.25, 48, 48.75, 49.5, 50.25, 51, 51.75, 52.5, 53.25, 54, 54.75, 55.5, 56.25, 57, 57.75, 58.5, 59.25, 60, 60.75, 61.5, 62.25, 63, 63.75, 64.5, 65.25, 66, 66.75, 67.5, 68.25, 69, 69.75, 70.5, 71.25, 72, 72.75, 73.5, 74.25, 75, 75.75, 76.5, 77.25, 78, 78.75, 79.5, 80.25, 81, 81.75, 82.5, 83.25, 84, 84.75, 85.5, 86.25, 87, 87.75, 88.5, 89.25, 90, 90.75, 91.5, 92.25, 93, 93.75, 94.5, 95.25, 96, 96.75, 97.5, 98.25, 99, 99.75, 100.5, 101.25, 102, 102.75, 103.5, 104.25, 105, 105.75, 106.5, 107.25, 108, 108.75, 109.5, 110.25, 111, 111.75, 112.5, 113.25, 114, 114.75, 115.5, 116.25, 117, 117.75, 118.5, 119.25, 120, 120.75, 121.5, 122.25, 123, 123.75, 124.5, 125.25, 126, 126.75, 127.5, 128.25, 129, 129.75, 130.5, 131.25, 132, 132.75, 133.5, 134.25, 135, 135.75, 136.5, 137.25, 138, 138.75, 139.5, 140.25, 141, 141.75, 142.5, 143.25, 144, 144.75, 145.5, 146.25, 147, 147.75, 148.5, 149.25, 150}; 
   
   TH1D *h1_h2_towerbackground_times_avgT_vs_course_x_4__27 = new TH1D("h1_h2_towerbackground_times_avgT_vs_course_x_4__27","h2_towerbackground_times_avgT_vs_course_x",200, xAxis43);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetBinContent(1,1);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetBinError(1,0.003015772);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetMinimum(0.0001);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetMaximum(10);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetEntries(109952);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetStats(0);

   ci = TColor::GetColor("#cc00ff");
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetLineColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetLineWidth(2);

   ci = TColor::GetColor("#cc00ff");
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetMarkerColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetMarkerStyle(33);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->SetMarkerSize(1.2);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetXaxis()->SetTitle("E_{T}^{Bkgd}(#eta, #phi) d#eta d#phi [GeV]");
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetXaxis()->SetRange(1,1);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetXaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetXaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetXaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetXaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetXaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetYaxis()->SetTitle("1/N dN/dE_{T}^{Bkgd} [GeV^{-1}]");
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetYaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetYaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetYaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetYaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetYaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetZaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetZaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetZaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetZaxis()->SetTitleOffset(1);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->GetZaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_4__27->Draw("SAME");
   Double_t xAxis44[201] = {0, 0.75, 1.5, 2.25, 3, 3.75, 4.5, 5.25, 6, 6.75, 7.5, 8.25, 9, 9.75, 10.5, 11.25, 12, 12.75, 13.5, 14.25, 15, 15.75, 16.5, 17.25, 18, 18.75, 19.5, 20.25, 21, 21.75, 22.5, 23.25, 24, 24.75, 25.5, 26.25, 27, 27.75, 28.5, 29.25, 30, 30.75, 31.5, 32.25, 33, 33.75, 34.5, 35.25, 36, 36.75, 37.5, 38.25, 39, 39.75, 40.5, 41.25, 42, 42.75, 43.5, 44.25, 45, 45.75, 46.5, 47.25, 48, 48.75, 49.5, 50.25, 51, 51.75, 52.5, 53.25, 54, 54.75, 55.5, 56.25, 57, 57.75, 58.5, 59.25, 60, 60.75, 61.5, 62.25, 63, 63.75, 64.5, 65.25, 66, 66.75, 67.5, 68.25, 69, 69.75, 70.5, 71.25, 72, 72.75, 73.5, 74.25, 75, 75.75, 76.5, 77.25, 78, 78.75, 79.5, 80.25, 81, 81.75, 82.5, 83.25, 84, 84.75, 85.5, 86.25, 87, 87.75, 88.5, 89.25, 90, 90.75, 91.5, 92.25, 93, 93.75, 94.5, 95.25, 96, 96.75, 97.5, 98.25, 99, 99.75, 100.5, 101.25, 102, 102.75, 103.5, 104.25, 105, 105.75, 106.5, 107.25, 108, 108.75, 109.5, 110.25, 111, 111.75, 112.5, 113.25, 114, 114.75, 115.5, 116.25, 117, 117.75, 118.5, 119.25, 120, 120.75, 121.5, 122.25, 123, 123.75, 124.5, 125.25, 126, 126.75, 127.5, 128.25, 129, 129.75, 130.5, 131.25, 132, 132.75, 133.5, 134.25, 135, 135.75, 136.5, 137.25, 138, 138.75, 139.5, 140.25, 141, 141.75, 142.5, 143.25, 144, 144.75, 145.5, 146.25, 147, 147.75, 148.5, 149.25, 150}; 
   
   TH1D *h1_h2_towerbackground_times_avgT_vs_course_x_5__28 = new TH1D("h1_h2_towerbackground_times_avgT_vs_course_x_5__28","h2_towerbackground_times_avgT_vs_course_x",200, xAxis44);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetBinContent(1,1);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetBinError(1,0.00301112);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetMinimum(0.0001);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetMaximum(10);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetEntries(110292);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetStats(0);

   ci = TColor::GetColor("#00ffff");
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetLineColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetLineWidth(2);

   ci = TColor::GetColor("#00ffff");
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetMarkerColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetMarkerStyle(34);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->SetMarkerSize(1.2);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetXaxis()->SetTitle("E_{T}^{Bkgd}(#eta, #phi) d#eta d#phi [GeV]");
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetXaxis()->SetRange(1,1);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetXaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetXaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetXaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetXaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetXaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetYaxis()->SetTitle("1/N dN/dE_{T}^{Bkgd} [GeV^{-1}]");
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetYaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetYaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetYaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetYaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetYaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetZaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetZaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetZaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetZaxis()->SetTitleOffset(1);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->GetZaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_5__28->Draw("SAME");
   Double_t xAxis45[201] = {0, 0.75, 1.5, 2.25, 3, 3.75, 4.5, 5.25, 6, 6.75, 7.5, 8.25, 9, 9.75, 10.5, 11.25, 12, 12.75, 13.5, 14.25, 15, 15.75, 16.5, 17.25, 18, 18.75, 19.5, 20.25, 21, 21.75, 22.5, 23.25, 24, 24.75, 25.5, 26.25, 27, 27.75, 28.5, 29.25, 30, 30.75, 31.5, 32.25, 33, 33.75, 34.5, 35.25, 36, 36.75, 37.5, 38.25, 39, 39.75, 40.5, 41.25, 42, 42.75, 43.5, 44.25, 45, 45.75, 46.5, 47.25, 48, 48.75, 49.5, 50.25, 51, 51.75, 52.5, 53.25, 54, 54.75, 55.5, 56.25, 57, 57.75, 58.5, 59.25, 60, 60.75, 61.5, 62.25, 63, 63.75, 64.5, 65.25, 66, 66.75, 67.5, 68.25, 69, 69.75, 70.5, 71.25, 72, 72.75, 73.5, 74.25, 75, 75.75, 76.5, 77.25, 78, 78.75, 79.5, 80.25, 81, 81.75, 82.5, 83.25, 84, 84.75, 85.5, 86.25, 87, 87.75, 88.5, 89.25, 90, 90.75, 91.5, 92.25, 93, 93.75, 94.5, 95.25, 96, 96.75, 97.5, 98.25, 99, 99.75, 100.5, 101.25, 102, 102.75, 103.5, 104.25, 105, 105.75, 106.5, 107.25, 108, 108.75, 109.5, 110.25, 111, 111.75, 112.5, 113.25, 114, 114.75, 115.5, 116.25, 117, 117.75, 118.5, 119.25, 120, 120.75, 121.5, 122.25, 123, 123.75, 124.5, 125.25, 126, 126.75, 127.5, 128.25, 129, 129.75, 130.5, 131.25, 132, 132.75, 133.5, 134.25, 135, 135.75, 136.5, 137.25, 138, 138.75, 139.5, 140.25, 141, 141.75, 142.5, 143.25, 144, 144.75, 145.5, 146.25, 147, 147.75, 148.5, 149.25, 150}; 
   
   TH1D *h1_h2_towerbackground_times_avgT_vs_course_x_6__29 = new TH1D("h1_h2_towerbackground_times_avgT_vs_course_x_6__29","h2_towerbackground_times_avgT_vs_course_x",200, xAxis45);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetBinContent(0,2.721088e-05);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetBinContent(1,1);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetBinError(0,1.571021e-05);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetBinError(1,0.003011693);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetMinimum(0.0001);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetMaximum(10);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetEntries(110250);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetStats(0);

   ci = TColor::GetColor("#cc6600");
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetLineColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetLineWidth(2);

   ci = TColor::GetColor("#cc6600");
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetMarkerColor(ci);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetMarkerStyle(24);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->SetMarkerSize(1.2);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetXaxis()->SetTitle("E_{T}^{Bkgd}(#eta, #phi) d#eta d#phi [GeV]");
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetXaxis()->SetRange(1,1);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetXaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetXaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetXaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetXaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetXaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetYaxis()->SetTitle("1/N dN/dE_{T}^{Bkgd} [GeV^{-1}]");
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetYaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetYaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetYaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetYaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetYaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetZaxis()->SetLabelFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetZaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetZaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetZaxis()->SetTitleOffset(1);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->GetZaxis()->SetTitleFont(42);
   h1_h2_towerbackground_times_avgT_vs_course_x_6__29->Draw("SAME");
   
   TLegend *leg = new TLegend(0.25,0.7,0.5,0.92,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetTextSize(0.04);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("h1_h2_towerbackground_times_avgT_vs_course_x_0","0-10 %","lp");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(20);
   entry->SetMarkerSize(1.2);
   entry->SetTextFont(42);
   entry=leg->AddEntry("h1_h2_towerbackground_times_avgT_vs_course_x_1","10-20 %","lp");

   ci = TColor::GetColor("#ff0000");
   entry->SetLineColor(ci);
   entry->SetLineStyle(1);
   entry->SetLineWidth(2);

   ci = TColor::GetColor("#ff0000");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1.2);
   entry->SetTextFont(42);
   entry=leg->AddEntry("h1_h2_towerbackground_times_avgT_vs_course_x_2","20-30 %","lp");

   ci = TColor::GetColor("#0000ff");
   entry->SetLineColor(ci);
   entry->SetLineStyle(1);
   entry->SetLineWidth(2);

   ci = TColor::GetColor("#0000ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(22);
   entry->SetMarkerSize(1.2);
   entry->SetTextFont(42);
   entry=leg->AddEntry("h1_h2_towerbackground_times_avgT_vs_course_x_3","30-40 %","lp");

   ci = TColor::GetColor("#009900");
   entry->SetLineColor(ci);
   entry->SetLineStyle(1);
   entry->SetLineWidth(2);

   ci = TColor::GetColor("#009900");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(23);
   entry->SetMarkerSize(1.2);
   entry->SetTextFont(42);
   entry=leg->AddEntry("h1_h2_towerbackground_times_avgT_vs_course_x_4","40-50 %","lp");

   ci = TColor::GetColor("#cc00ff");
   entry->SetLineColor(ci);
   entry->SetLineStyle(1);
   entry->SetLineWidth(2);

   ci = TColor::GetColor("#cc00ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(33);
   entry->SetMarkerSize(1.2);
   entry->SetTextFont(42);
   entry=leg->AddEntry("h1_h2_towerbackground_times_avgT_vs_course_x_5","50-60 %","lp");

   ci = TColor::GetColor("#00ffff");
   entry->SetLineColor(ci);
   entry->SetLineStyle(1);
   entry->SetLineWidth(2);

   ci = TColor::GetColor("#00ffff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(34);
   entry->SetMarkerSize(1.2);
   entry->SetTextFont(42);
   entry=leg->AddEntry("h1_h2_towerbackground_times_avgT_vs_course_x_6","60-70 %","lp");

   ci = TColor::GetColor("#cc6600");
   entry->SetLineColor(ci);
   entry->SetLineStyle(1);
   entry->SetLineWidth(2);

   ci = TColor::GetColor("#cc6600");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(24);
   entry->SetMarkerSize(1.2);
   entry->SetTextFont(42);
   leg->Draw();
   TLatex *   tex = new TLatex(0.5,0.85,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.5,0.78,"2024 Au+Au 200 GeV");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
