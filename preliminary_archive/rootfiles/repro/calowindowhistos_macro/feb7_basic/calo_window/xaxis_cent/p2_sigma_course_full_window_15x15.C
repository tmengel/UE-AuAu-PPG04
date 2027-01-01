#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_15x15()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-0.002673988,90.66667,10.80995);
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
   
   TProfile *p2_sigma_course_full_window_15x15 = new TProfile("p2_sigma_course_full_window_15x15","p2_sigma_course_full_window_15x15",8, xAxis   p2_sigma_course_full_window_15x15->SetBinEntries(1,95004);
   p2_sigma_course_full_window_15x15->SetBinEntries(2,108849);
   p2_sigma_course_full_window_15x15->SetBinEntries(3,110276);
   p2_sigma_course_full_window_15x15->SetBinEntries(4,110721);
   p2_sigma_course_full_window_15x15->SetBinEntries(5,110995);
   p2_sigma_course_full_window_15x15->SetBinEntries(6,111325);
   p2_sigma_course_full_window_15x15->SetBinEntries(7,111428);
   p2_sigma_course_full_window_15x15->SetBinEntries(8,111906);
   p2_sigma_course_full_window_15x15->SetBinEntries(9,156604);
   p2_sigma_course_full_window_15x15->SetBinContent(1,935578.4);
   p2_sigma_course_full_window_15x15->SetBinContent(2,941371.2);
   p2_sigma_course_full_window_15x15->SetBinContent(3,795114.8);
   p2_sigma_course_full_window_15x15->SetBinContent(4,633387.9);
   p2_sigma_course_full_window_15x15->SetBinContent(5,486517);
   p2_sigma_course_full_window_15x15->SetBinContent(6,368767.3);
   p2_sigma_course_full_window_15x15->SetBinContent(7,282037.8);
   p2_sigma_course_full_window_15x15->SetBinContent(8,225324.4);
   p2_sigma_course_full_window_15x15->SetBinContent(9,262583.5);
   p2_sigma_course_full_window_15x15->SetBinError(1,3170.145);
   p2_sigma_course_full_window_15x15->SetBinError(2,2993.497);
   p2_sigma_course_full_window_15x15->SetBinError(3,2521.453);
   p2_sigma_course_full_window_15x15->SetBinError(4,2009.932);
   p2_sigma_course_full_window_15x15->SetBinError(5,1543.264);
   p2_sigma_course_full_window_15x15->SetBinError(6,1168.826);
   p2_sigma_course_full_window_15x15->SetBinError(7,893.0639);
   p2_sigma_course_full_window_15x15->SetBinError(8,709.8238);
   p2_sigma_course_full_window_15x15->SetBinError(9,695.6022);
   p2_sigma_course_full_window_15x15->SetEntries(1027108);
   p2_sigma_course_full_window_15x15->SetStats(0);
   p2_sigma_course_full_window_15x15->SetLineWidth(2);
   p2_sigma_course_full_window_15x15->SetMarkerStyle(20);
   p2_sigma_course_full_window_15x15->SetMarkerSize(1.2);
   p2_sigma_course_full_window_15x15->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_15x15->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_15x15->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_15x15->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_15x15->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_15x15->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_15x15->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_15x15->GetYaxis()->SetTitle("#bar{#sigma}^{15x15} [GeV]");
   p2_sigma_course_full_window_15x15->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_15x15->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_15x15->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_15x15->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_15x15->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_15x15->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_15x15->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_15x15->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_15x15->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_15x15->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_15x15->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_15x15->Draw("");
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
      tex = new TLatex(0.45,0.75,"15x15 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
