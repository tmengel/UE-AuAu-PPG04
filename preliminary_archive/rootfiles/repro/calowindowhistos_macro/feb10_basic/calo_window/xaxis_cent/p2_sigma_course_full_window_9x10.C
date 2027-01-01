#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_9x10()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:46 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.04925125,90.66667,7.811341);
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
   
   TProfile *p2_sigma_course_full_window_9x10 = new TProfile("p2_sigma_course_full_window_9x10","p2_sigma_course_full_window_9x10",8, xAxis   p2_sigma_course_full_window_9x10->SetBinEntries(1,98852);
   p2_sigma_course_full_window_9x10->SetBinEntries(2,110450);
   p2_sigma_course_full_window_9x10->SetBinEntries(3,110257);
   p2_sigma_course_full_window_9x10->SetBinEntries(4,110141);
   p2_sigma_course_full_window_9x10->SetBinEntries(5,109952);
   p2_sigma_course_full_window_9x10->SetBinEntries(6,110292);
   p2_sigma_course_full_window_9x10->SetBinEntries(7,110253);
   p2_sigma_course_full_window_9x10->SetBinEntries(8,110649);
   p2_sigma_course_full_window_9x10->SetBinEntries(9,154796);
   p2_sigma_course_full_window_9x10->SetBinContent(1,704175);
   p2_sigma_course_full_window_9x10->SetBinContent(2,685005.6);
   p2_sigma_course_full_window_9x10->SetBinContent(3,568049.9);
   p2_sigma_course_full_window_9x10->SetBinContent(4,452981.4);
   p2_sigma_course_full_window_9x10->SetBinContent(5,350015.6);
   p2_sigma_course_full_window_9x10->SetBinContent(6,268125.9);
   p2_sigma_course_full_window_9x10->SetBinContent(7,206326.4);
   p2_sigma_course_full_window_9x10->SetBinContent(8,165547.4);
   p2_sigma_course_full_window_9x10->SetBinContent(9,193779.2);
   p2_sigma_course_full_window_9x10->SetBinError(1,2274.503);
   p2_sigma_course_full_window_9x10->SetBinError(2,2099.896);
   p2_sigma_course_full_window_9x10->SetBinError(3,1748.45);
   p2_sigma_course_full_window_9x10->SetBinError(4,1397.969);
   p2_sigma_course_full_window_9x10->SetBinError(5,1082.623);
   p2_sigma_course_full_window_9x10->SetBinError(6,828.6487);
   p2_sigma_course_full_window_9x10->SetBinError(7,637.3407);
   p2_sigma_course_full_window_9x10->SetBinError(8,509.0344);
   p2_sigma_course_full_window_9x10->SetBinError(9,501.051);
   p2_sigma_course_full_window_9x10->SetEntries(1025642);
   p2_sigma_course_full_window_9x10->SetStats(0);
   p2_sigma_course_full_window_9x10->SetLineWidth(2);
   p2_sigma_course_full_window_9x10->SetMarkerStyle(20);
   p2_sigma_course_full_window_9x10->SetMarkerSize(1.2);
   p2_sigma_course_full_window_9x10->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_9x10->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_9x10->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_9x10->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_9x10->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_9x10->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_9x10->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_9x10->GetYaxis()->SetTitle("#bar{#sigma}^{9x10} [GeV]");
   p2_sigma_course_full_window_9x10->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_9x10->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_9x10->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_9x10->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_9x10->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_9x10->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_9x10->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_9x10->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_9x10->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_9x10->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_9x10->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_9x10->Draw("");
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
      tex = new TLatex(0.45,0.75,"9x10 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
