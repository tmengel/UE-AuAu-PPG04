#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_17x17()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.006135623,90.66667,10.84382);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   Double_t xAxis[9] = {0, 10, 20, 30, 40, 50, 60, 70, 80}; 
   
   TProfile *p2_sigma_course_full_window_17x17 = new TProfile("p2_sigma_course_full_window_17x17","p2_sigma_course_full_window_17x17",8, xAxis   p2_sigma_course_full_window_17x17->SetBinEntries(1,95004);
   p2_sigma_course_full_window_17x17->SetBinEntries(2,108849);
   p2_sigma_course_full_window_17x17->SetBinEntries(3,110276);
   p2_sigma_course_full_window_17x17->SetBinEntries(4,110721);
   p2_sigma_course_full_window_17x17->SetBinEntries(5,110995);
   p2_sigma_course_full_window_17x17->SetBinEntries(6,111325);
   p2_sigma_course_full_window_17x17->SetBinEntries(7,111428);
   p2_sigma_course_full_window_17x17->SetBinEntries(8,111906);
   p2_sigma_course_full_window_17x17->SetBinEntries(9,156604);
   p2_sigma_course_full_window_17x17->SetBinContent(1,938421.6);
   p2_sigma_course_full_window_17x17->SetBinContent(2,941970.8);
   p2_sigma_course_full_window_17x17->SetBinContent(3,795175.7);
   p2_sigma_course_full_window_17x17->SetBinContent(4,634204.9);
   p2_sigma_course_full_window_17x17->SetBinContent(5,487523.8);
   p2_sigma_course_full_window_17x17->SetBinContent(6,370279.2);
   p2_sigma_course_full_window_17x17->SetBinContent(7,283422.8);
   p2_sigma_course_full_window_17x17->SetBinContent(8,226868.1);
   p2_sigma_course_full_window_17x17->SetBinContent(9,264296.3);
   p2_sigma_course_full_window_17x17->SetBinError(1,3230.518);
   p2_sigma_course_full_window_17x17->SetBinError(2,3044.939);
   p2_sigma_course_full_window_17x17->SetBinError(3,2563.73);
   p2_sigma_course_full_window_17x17->SetBinError(4,2045.968);
   p2_sigma_course_full_window_17x17->SetBinError(5,1571.815);
   p2_sigma_course_full_window_17x17->SetBinError(6,1192.438);
   p2_sigma_course_full_window_17x17->SetBinError(7,912.0488);
   p2_sigma_course_full_window_17x17->SetBinError(8,726.0347);
   p2_sigma_course_full_window_17x17->SetBinError(9,711.4547);
   p2_sigma_course_full_window_17x17->SetEntries(1027108);
   p2_sigma_course_full_window_17x17->SetStats(0);
   p2_sigma_course_full_window_17x17->SetLineWidth(2);
   p2_sigma_course_full_window_17x17->SetMarkerStyle(20);
   p2_sigma_course_full_window_17x17->SetMarkerSize(1.2);
   p2_sigma_course_full_window_17x17->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_17x17->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_17x17->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_17x17->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_17x17->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_17x17->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_17x17->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_17x17->GetYaxis()->SetTitle("#bar{#sigma}^{17x17} [GeV]");
   p2_sigma_course_full_window_17x17->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_17x17->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_17x17->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_17x17->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_17x17->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_17x17->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_17x17->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_17x17->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_17x17->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_17x17->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_17x17->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_17x17->Draw("");
   TLatex *   tex = new TLatex(0.45,0.85,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.8,"2024 Au+Au 200 GeV");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.75,"17x17 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
