#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent27()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.544017,227.8704,20.08277);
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
   
   Double_t g_avg_et_cent27_fx1068[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent27_fy1068[8] = { 0.08926837, 0.3521555, 1.047796, 2.600408, 4.829233, 7.73558, 11.34659, 14.53956 };
   Double_t g_avg_et_cent27_fex1068[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent27_fey1068[8] = { 0.0001484559, 0.0005915721, 0.001777688, 0.004464188, 0.00840229, 0.01361706, 0.02009811, 0.02595017 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent27_fx1068,g_avg_et_cent27_fy1068,g_avg_et_cent27_fex1068,g_avg_et_cent27_fey1068);
   gre->SetName("g_avg_et_cent27");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent271068 = new TH1F("Graph_g_avg_et_cent271068","Graph",100,0,185.8);
   Graph_g_avg_et_cent271068->SetMinimum(0);
   Graph_g_avg_et_cent271068->SetMaximum(18.90143);
   Graph_g_avg_et_cent271068->SetDirectory(nullptr);
   Graph_g_avg_et_cent271068->SetStats(0);
   Graph_g_avg_et_cent271068->SetLineWidth(2);
   Graph_g_avg_et_cent271068->SetMarkerStyle(20);
   Graph_g_avg_et_cent271068->SetMarkerSize(1.2);
   Graph_g_avg_et_cent271068->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent271068->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent271068->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent271068->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent271068->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent271068->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent271068->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent271068->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent271068->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent271068->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent271068->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent271068->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent271068->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent271068->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent271068->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent271068->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent271068->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent271068->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent271068->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent271068->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent271068);
   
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
      tex = new TLatex(0.19,0.75,"54-56%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
