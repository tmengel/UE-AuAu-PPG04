#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_3x4()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:45 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.08401956,90.66667,2.476717);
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
   
   TProfile *p2_sigma_course_full_window_3x4 = new TProfile("p2_sigma_course_full_window_3x4","p2_sigma_course_full_window_3x4",8, xAxis   p2_sigma_course_full_window_3x4->SetBinEntries(1,98852);
   p2_sigma_course_full_window_3x4->SetBinEntries(2,110450);
   p2_sigma_course_full_window_3x4->SetBinEntries(3,110257);
   p2_sigma_course_full_window_3x4->SetBinEntries(4,110141);
   p2_sigma_course_full_window_3x4->SetBinEntries(5,109952);
   p2_sigma_course_full_window_3x4->SetBinEntries(6,110292);
   p2_sigma_course_full_window_3x4->SetBinEntries(7,110253);
   p2_sigma_course_full_window_3x4->SetBinEntries(8,110649);
   p2_sigma_course_full_window_3x4->SetBinEntries(9,154796);
   p2_sigma_course_full_window_3x4->SetBinContent(1,223930);
   p2_sigma_course_full_window_3x4->SetBinContent(2,211609.9);
   p2_sigma_course_full_window_3x4->SetBinContent(3,175057);
   p2_sigma_course_full_window_3x4->SetBinContent(4,142494);
   p2_sigma_course_full_window_3x4->SetBinContent(5,113734.9);
   p2_sigma_course_full_window_3x4->SetBinContent(6,90155.58);
   p2_sigma_course_full_window_3x4->SetBinContent(7,71424.46);
   p2_sigma_course_full_window_3x4->SetBinContent(8,58639.32);
   p2_sigma_course_full_window_3x4->SetBinContent(9,69810.42);
   p2_sigma_course_full_window_3x4->SetBinError(1,714.9143);
   p2_sigma_course_full_window_3x4->SetBinError(2,639.9802);
   p2_sigma_course_full_window_3x4->SetBinError(3,530.6754);
   p2_sigma_course_full_window_3x4->SetBinError(4,432.8672);
   p2_sigma_course_full_window_3x4->SetBinError(5,346.3739);
   p2_sigma_course_full_window_3x4->SetBinError(6,274.568);
   p2_sigma_course_full_window_3x4->SetBinError(7,217.6254);
   p2_sigma_course_full_window_3x4->SetBinError(8,178.0184);
   p2_sigma_course_full_window_3x4->SetBinError(9,178.4652);
   p2_sigma_course_full_window_3x4->SetEntries(1025642);
   p2_sigma_course_full_window_3x4->SetStats(0);
   p2_sigma_course_full_window_3x4->SetLineWidth(2);
   p2_sigma_course_full_window_3x4->SetMarkerStyle(20);
   p2_sigma_course_full_window_3x4->SetMarkerSize(1.2);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_3x4->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetTitle("#bar{#sigma}^{3x4} [GeV]");
   p2_sigma_course_full_window_3x4->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_3x4->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_3x4->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_3x4->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_3x4->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_3x4->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_3x4->Draw("");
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
      tex = new TLatex(0.45,0.75,"3x4 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
