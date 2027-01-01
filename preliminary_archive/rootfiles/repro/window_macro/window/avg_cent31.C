#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent31()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-2.130209,227.8704,12.07118);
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
   
   Double_t g_avg_et_cent31_fx1072[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent31_fy1072[8] = { 0.05380014, 0.2122467, 0.630997, 1.56505, 2.904033, 4.651182, 6.819283, 8.739319 };
   Double_t g_avg_et_cent31_fex1072[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent31_fey1072[8] = { 0.000112662, 0.0004491942, 0.001350435, 0.003395628, 0.006394158, 0.01038459, 0.01534844, 0.01980768 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent31_fx1072,g_avg_et_cent31_fy1072,g_avg_et_cent31_fex1072,g_avg_et_cent31_fey1072);
   gre->SetName("g_avg_et_cent31");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent311072 = new TH1F("Graph_g_avg_et_cent311072","Graph",100,0,185.8);
   Graph_g_avg_et_cent311072->SetMinimum(0);
   Graph_g_avg_et_cent311072->SetMaximum(11.36111);
   Graph_g_avg_et_cent311072->SetDirectory(nullptr);
   Graph_g_avg_et_cent311072->SetStats(0);
   Graph_g_avg_et_cent311072->SetLineWidth(2);
   Graph_g_avg_et_cent311072->SetMarkerStyle(20);
   Graph_g_avg_et_cent311072->SetMarkerSize(1.2);
   Graph_g_avg_et_cent311072->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent311072->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent311072->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent311072->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent311072->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent311072->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent311072->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent311072->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent311072->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent311072->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent311072->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent311072->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent311072->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent311072->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent311072->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent311072->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent311072->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent311072->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent311072->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent311072->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent311072);
   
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
      tex = new TLatex(0.19,0.75,"62-64%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
