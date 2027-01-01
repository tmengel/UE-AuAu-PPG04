#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent18()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-9.047797,227.8704,51.27085);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et_cent18_fx1059[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent18_fy1059[8] = { 0.2270221, 0.8967237, 2.670676, 6.636539, 12.32969, 19.75648, 28.97169, 37.11917 };
   Double_t g_avg_et_cent18_fex1059[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent18_fey1059[8] = { 0.0002547131, 0.001013448, 0.003047364, 0.007644373, 0.01436964, 0.02328029, 0.03434078, 0.04432805 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent18_fx1059,g_avg_et_cent18_fy1059,g_avg_et_cent18_fex1059,g_avg_et_cent18_fey1059);
   gre->SetName("g_avg_et_cent18");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent181059 = new TH1F("Graph_g_avg_et_cent181059","Graph",100,0,185.8);
   Graph_g_avg_et_cent181059->SetMinimum(0);
   Graph_g_avg_et_cent181059->SetMaximum(48.25492);
   Graph_g_avg_et_cent181059->SetDirectory(nullptr);
   Graph_g_avg_et_cent181059->SetStats(0);
   Graph_g_avg_et_cent181059->SetLineWidth(2);
   Graph_g_avg_et_cent181059->SetMarkerStyle(20);
   Graph_g_avg_et_cent181059->SetMarkerSize(1.2);
   Graph_g_avg_et_cent181059->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent181059->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent181059->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent181059->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent181059->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent181059->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent181059->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent181059->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent181059->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent181059->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent181059->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent181059->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent181059->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent181059->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent181059->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent181059->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent181059->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent181059->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent181059->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent181059->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent181059);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"36-38%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
